"""The registry of reference datasets. One entry per mathematical function."""

import itertools
import math
from fractions import Fraction

import mpmath
import numpy as np
import scipy.integrate as si
import scipy.interpolate as sp
import scipy.optimize as so
import scipy.signal as sg
import scipy.special as sc
import scipy.stats as st

from .spec import NEAR_THRESHOLD, POLE, PRECISIONS, Spec


def _decades() -> list[float]:
    # 1e-300 .. 1e300 every 10 decades. float("1eK") is correctly rounded, so
    # the grid does not depend on the platform's pow().
    return [float(f"1e{k}") for k in range(-300, 301, 10)]


def _erfcx_grid() -> list[tuple[float]]:
    # Dense uniform part, step 0.25 (exact in binary), covering the
    # transition from the series/continued-fraction regions.
    dense = [i / 4 for i in range(-120, 121)]
    decades = _decades()
    points = sorted(set(dense + decades + [-d for d in decades]))
    return [(x,) for x in points]


def _mp_erfcx(x: mpmath.mpf) -> mpmath.mpf:
    if x < 10**6:
        return mpmath.exp(x * x) * mpmath.erfc(x)
    # mpmath's erfc overflows internally for x > ~1e154, so large x uses the
    # asymptotic series erfcx(x) = 1/(x sqrt(pi)) * sum (-1)^n (2n-1)!! / (2x^2)^n
    # (Abramowitz & Stegun 7.1.23). For real x > 0 the series is enveloping:
    # the error is smaller than the first omitted term, which we drive below
    # the working precision.
    eps = mpmath.mpf(10) ** (-mpmath.mp.dps - 5)
    total, term, n = mpmath.mpf(1), mpmath.mpf(1), 0
    while abs(term) > eps:
        n += 1
        term *= -(2 * n - 1) / (2 * x * x)
        total += term
    return total / (x * mpmath.sqrt(mpmath.pi))


ERFCX = Spec(
    name="erfcx",
    description="Scaled complementary error function erfcx(x) = exp(x^2) erfc(x)",
    inputs=("x",),
    tolerance=1e-13,
    tolerance_reason=(
        "For negative x the value is about 2*exp(x^2), and merely rounding x^2 to a "
        "double costs up to x^2 * 2^-53 relative error (about 8e-14 at x = -26.6, "
        "the overflow edge); 1e-13 accepts that unavoidable loss and nothing more"
    ),
    grid_description=(
        "x = -30..30 step 0.25, plus +-10^k for k = -300..300 step 10; "
        "negative x below about -26.6 overflows"
    ),
    grid=_erfcx_grid,
    mpmath_fn=_mp_erfcx,
    scipy_name="scipy.special.erfcx",
    scipy_fn=sc.erfcx,
)

# --- gamma -----------------------------------------------------------------


def _gamma_grid() -> list[tuple[float]]:
    # x = -30..180 step 0.25 (exact in binary): every pole from 0 to -30, the
    # half-integers between them, and the overflow edge near 171.62; plus
    # +-10^-k for tiny |x|, where gamma(x) is about 1/x.
    dense = [i / 4 for i in range(-120, 721)]
    tiny = [d for d in _decades() if d < 1e-5]
    points = sorted(set(dense + tiny + [-d for d in tiny]))
    return [(x,) for x in points]


def _gamma_tags(x: float) -> list[str]:
    return [POLE] if x <= 0 and x == int(x) else []


GAMMA = Spec(
    name="gamma",
    description="Gamma function gamma(x) for real x",
    inputs=("x",),
    tolerance=1e-13,
    tolerance_reason=(
        "gamma(x) grows like ((x + g - 1/2)/e)^(x - 1/2); rounding the base to a double is "
        "amplified by the exponent, up to 171 * 2^-53 (about 2e-14) at the overflow edge "
        "x = 171.6, and by the same amount through the reflection formula for negative x; "
        "1e-13 allows that plus a few ulps of further arithmetic"
    ),
    grid_description=(
        "x = -30..180 step 0.25 (poles at 0, -1, ..., -30; overflow above about 171.62), "
        "plus +-10^k for k = -300..-10 step 10"
    ),
    grid=_gamma_grid,
    mpmath_fn=mpmath.gamma,
    scipy_name="scipy.special.gamma",
    scipy_fn=sc.gamma,
    input_tags=_gamma_tags,
)


# --- erfc ------------------------------------------------------------------


def _erfc_grid() -> list[tuple[float]]:
    # Dense part through the whole range where erfc is not 0 or 2 in double
    # precision (it underflows completely near x = 27.3), plus decades.
    dense = [i / 4 for i in range(-40, 121)]
    decades = _decades()
    points = sorted(set(dense + decades + [-d for d in decades]))
    return [(x,) for x in points]


def _mp_erfc(x: mpmath.mpf) -> mpmath.mpf:
    if x < 10**6:
        return mpmath.erfc(x)
    # mpmath's erfc overflows internally for x > ~1e154; use the tested
    # asymptotic series of erfcx instead (mpmath numbers do not underflow).
    return _mp_erfcx(x) * mpmath.exp(-x * x)


ERFC = Spec(
    name="erfc",
    description="Complementary error function erfc(x) = 1 - erf(x)",
    inputs=("x",),
    tolerance=1e-13,
    tolerance_reason=(
        "For positive x the value is about exp(-x^2)/(x sqrt(pi)), and merely rounding x^2 "
        "to a double costs up to x^2 * 2^-53 relative error (about 8e-14 at x = 26.5, where "
        "the result becomes subnormal); 1e-13 accepts that unavoidable loss and nothing more"
    ),
    grid_description=(
        "x = -10..30 step 0.25, plus +-10^k for k = -300..300 step 10; "
        "results are subnormal from about x = 26.6 and zero beyond about 27.3"
    ),
    grid=_erfc_grid,
    mpmath_fn=_mp_erfc,
    scipy_name="scipy.special.erfc",
    scipy_fn=sc.erfc,
)


# --- erf -------------------------------------------------------------------


def _erf_grid() -> list[tuple[float]]:
    # erf is odd, so every point comes with its negative. Dense part through
    # the range where erf is not +-1 in double precision (it rounds to 1 from
    # about x = 5.9), small arguments 10^-k where 1 - erfc(x) would cancel,
    # decades, and the subnormal and smallest normal doubles.
    dense = [i / 4 for i in range(25)]
    small = [float(f"1e-{k}") for k in range(1, 21)]
    tiny = [5e-324, 1e-310, 2.0**-1022]
    positive = dense + small + _decades() + tiny
    points = sorted(set(positive + [-x for x in positive]))
    return [(x,) for x in points]


ERF = Spec(
    name="erf",
    description="Error function erf(x) = 2/sqrt(pi) * integral from 0 to x of exp(-t^2) dt",
    inputs=("x",),
    tolerance=1e-13,
    tolerance_reason=(
        "erf is well conditioned everywhere: |x erf'(x) / erf(x)| <= 1 (the bound is reached "
        "as x -> 0), so an exact input costs nothing beyond a few ulps of arithmetic (the "
        "Maclaurin series near 0 and 1 - erfc(x) where erfc(x) <= 1/2 both reach that). "
        "1e-13 as for the other functions"
    ),
    grid_description=(
        "x = 0..6 step 0.25, 10^-k for k = 1..20, 10^k for k = -300..300 step 10, 5e-324, "
        "1e-310 and 2^-1022, each with its negative; erf(x) rounds to +-1 from about "
        "|x| = 5.9"
    ),
    grid=_erf_grid,
    mpmath_fn=mpmath.erf,
    scipy_name="scipy.special.erf",
    scipy_fn=sc.erf,
)


# --- erfinv ----------------------------------------------------------------


def _erfinv_grid() -> list[tuple[float]]:
    # erfinv is odd, so every point comes with its negative. The bulk in steps
    # of 1/64 (exact), small arguments 10^-k where 1 - p rounds (to exactly 1
    # below about 1.1e-16), decades and the subnormal and smallest normal
    # doubles, and the doubles nearest 1 - 10^-k, where the quantile grows like
    # sqrt(-ln(1 - |p|)); p = +-1 are the poles.
    bulk = [i / 64 for i in range(64)]
    small = [float(f"1e-{k}") for k in range(1, 21)] + [
        float(f"1e-{k}") for k in range(30, 301, 10)
    ]
    upper = [1 - float(f"1e-{k}") for k in range(1, 17)]
    tiny = [5e-324, 1e-310, 2.0**-1022]
    positive = bulk + small + upper + tiny + [1.0]
    points = sorted(set(positive + [-p for p in positive]))
    return [(p,) for p in points]


def _erfinv_tags(p: float) -> list[str]:
    # erfinv is -inf at p = -1 and +inf at p = 1.
    return [POLE] if p in (-1.0, 1.0) else []


ERFINV = Spec(
    name="erfinv",
    description="Inverse error function erfinv(p): the x with erf(x) = p (-1 <= p <= 1)",
    inputs=("p",),
    tolerance=1e-13,
    tolerance_reason=(
        "The input p is an exact double and the quantity a method needs near the poles, "
        "1 - |p|, is exact for |p| >= 1/2 (Sterbenz's lemma), so nothing beyond a few ulps of "
        "arithmetic is unavoidable (SciPy's erfinv, Boost's method, reaches about 1e-16). "
        "erfinv is well conditioned near 0 (|p erfinv'(p) / erfinv(p)| -> 1) and "
        "ill-conditioned in p near +-1 (|p / (x erf'(x))| grows without bound), but that only "
        "matters for an inexact p. 1e-13 as for the other functions"
    ),
    grid_description=(
        "p = i/64 for i = 0..63, 10^-k for k = 1..20 and 30..300 step 10, the doubles nearest "
        "1 - 10^-k for k = 1..16 (the last is 1 - 2^-53), 5e-324, 1e-310 and 2^-1022, each "
        "with its negative; p = -1 and p = 1 are tagged pole (the quantile is -inf and +inf)"
    ),
    grid=_erfinv_grid,
    mpmath_fn=mpmath.erfinv,
    scipy_name="scipy.special.erfinv",
    scipy_fn=sc.erfinv,
    input_tags=_erfinv_tags,
)


# --- dawson ----------------------------------------------------------------


def _dawson_grid() -> list[tuple[float]]:
    # Dawson's integral is odd, so every point comes with its negative. Steps
    # of 1/16 (exact) through the Maclaurin range and the maximum near
    # x = 0.924, steps of 1/4 out to 15 where F(x) is close to its asymptote
    # 1/(2x), small arguments 10^-k, decades, the subnormal and smallest normal
    # doubles and the largest double (F is 1/(2x), a subnormal, there).
    fine = [i / 16 for i in range(49)]
    coarse = [i / 4 for i in range(12, 61)]
    small = [float(f"1e-{k}") for k in range(1, 21)]
    tiny = [5e-324, 1e-310, 2.0**-1022]
    positive = fine + coarse + small + _decades() + tiny + [_MAX_DOUBLE]
    points = sorted(set(positive + [-x for x in positive]))
    return [(x,) for x in points]


_MAX_DOUBLE = 1.7976931348623157e308


def _mp_dawson(x: mpmath.mpf) -> mpmath.mpf:
    # F(x) = sqrt(pi)/2 exp(-x^2) erfi(x): the definition (DLMF 7.2.5) with
    # erfi(x) = 2/sqrt(pi) * integral from 0 to x of exp(t^2) dt.
    # x^2 is exact at 50 digits for every double x (106 bits), and mpmath
    # numbers do not overflow, so this holds up to the largest double (tested
    # against the confluent hypergeometric route, the Maclaurin and the
    # asymptotic series).
    return mpmath.sqrt(mpmath.pi) / 2 * mpmath.exp(-x * x) * mpmath.erfi(x)


DAWSON = Spec(
    name="dawson",
    description="Dawson's integral F(x) = exp(-x^2) * integral from 0 to x of exp(t^2) dt",
    inputs=("x",),
    tolerance=1e-13,
    tolerance_reason=(
        "F is well conditioned everywhere: |x F'(x) / F(x)| = |x (1 - 2x F(x)) / F(x)| is 1 "
        "as x -> 0 and as x -> infinity and at most about 1.37 (near x = 2.09) in between, "
        "and F has no zero except x = 0, so an exact input costs nothing beyond a few ulps "
        "of arithmetic. 1e-13 as for the other functions. SciPy's dawsn (the Faddeeva "
        "package) is within 1.3e-15 at every point (worst at x = +-0.0625)"
    ),
    grid_description=(
        "x = 0..3 step 1/16, 3..15 step 1/4, 10^-k for k = 1..20, 10^k for "
        "k = -300..300 step 10, 5e-324, 1e-310, 2^-1022 and the largest double, each with its "
        "negative; F(x) is close to 1/(2x) for large |x| and a subnormal at the largest double"
    ),
    grid=_dawson_grid,
    mpmath_fn=_mp_dawson,
    scipy_name="scipy.special.dawsn",
    scipy_fn=sc.dawsn,
)


# --- faddeeva --------------------------------------------------------------

# Real and imaginary parts of z = x + iy. The grid is the closed upper half
# plane y >= 0, where neither part of w has a zero except Im w on x = 0 (see
# the tolerance reason). Each value comes with its negative in x, because
# w(-x + iy) is the complex conjugate of w(x + iy). The values sample every
# region of the usual algorithms (Maclaurin series, Taylor tiles, continued
# fraction and asymptotic series) and the thin wedges along the two axes.
_FADDEEVA_X = [
    5e-324,
    1e-300,
    1e-20,
    1e-10,
    0.01,
    0.1,
    0.25,
    0.5,
    1.0,
    1.5,
    2.0,
    3.0,
    4.0,
    5.0,
    6.0,
    6.5,
    7.0,
    8.0,
    10.0,
    15.0,
    20.0,
    26.0,
    27.0,
    30.0,
    100.0,
    1e3,
    1e6,
    1e10,
    1e20,
    1e100,
    1e300,
    1.7976931348623157e308,
]
_FADDEEVA_Y = [
    0.0,
    5e-324,
    1e-300,
    1e-20,
    1e-10,
    1e-5,
    0.01,
    0.1,
    0.25,
    0.5,
    1.0,
    1.5,
    2.0,
    3.0,
    5.0,
    6.5,
    7.0,
    10.0,
    30.0,
    100.0,
    1e3,
    1e6,
    1e10,
    1e20,
    1e100,
    1e300,
    1.7976931348623157e308,
]


def _faddeeva_grid() -> list[tuple[float, float]]:
    xs = sorted([0.0] + _FADDEEVA_X + [-x for x in _FADDEEVA_X])
    return [(x, y) for x in xs for y in _FADDEEVA_Y]


def _mp_faddeeva(x: mpmath.mpf, y: mpmath.mpf) -> tuple[mpmath.mpf, mpmath.mpf]:
    # w(z) = exp(-z^2) erfc(-iz) (DLMF 7.2.3) for z = x + iy, y >= 0.
    if y == 0:
        # On the real axis w(x) = exp(-x^2) + 2i/sqrt(pi) F(x) with Dawson's
        # integral F (DLMF 7.5.1 with erfc(-ix) = 1 + i erfi(x)).
        return mpmath.exp(-x * x), 2 / mpmath.sqrt(mpmath.pi) * _mp_dawson(x)
    if x == 0:
        # On the imaginary axis w(iy) = erfcx(y), real.
        return _mp_erfcx(y), mpmath.mpf(0)
    # Off the axes one part of w can be smaller than |w| by the ratio of |x|
    # and y (Re w is about y / (sqrt(pi) |z|^2) and Im w about x / (sqrt(pi)
    # |z|^2) for large |z|, and Re w is exp(-x^2) near the real axis), and the
    # product exp(-z^2) erfc(-iz) carries an absolute error of a few ulps of
    # |w| into each part. Extra digits cover that ratio (up to about 630);
    # the 50- and 100-digit agreement confirms it point by point.
    extra = int(abs(mpmath.log10(abs(x)) - mpmath.log10(y))) + 20
    with mpmath.extradps(extra):
        z = mpmath.mpc(x, y)
        if x * x + y * y < 10**12:
            value = mpmath.exp(-z * z) * mpmath.erfc(-1j * z)
        else:
            value = _mp_faddeeva_asymptotic(z)
    return +value.real, +value.imag


def _mp_faddeeva_asymptotic(z: mpmath.mpc) -> mpmath.mpc:
    # mpmath's complex erfc is wrong for |z| around 1e100 and overflows for
    # larger |z| (tested), so |z| >= 1e6 uses the asymptotic series
    # w(z) = i/(sqrt(pi) z) * sum (2k-1)!! / (2z^2)^k (DLMF 7.12.1 with
    # w(z) = exp(-z^2) erfc(-iz)). For y > 0, w(z) = (i/pi) * integral of
    # exp(-t^2) / (z - t) dt (DLMF 7.7.2), and expanding 1/(z - t) shows that
    # the error after k terms is about the size of the next term (plus
    # exp(-|z|^2/4) / y, far below it), which we drive below the working
    # precision; terms shrink by (2k+1) / (2|z|^2) <= 1e-11 per step.
    eps = mpmath.mpf(10) ** (-mpmath.mp.dps - 5)
    total, term, k = mpmath.mpc(1), mpmath.mpc(1), 0
    while abs(term) > eps:
        term *= (2 * k + 1) / (2 * z * z)
        total += term
        k += 1
    return 1j / (mpmath.sqrt(mpmath.pi) * z) * total


def _sc_faddeeva(x: float, y: float) -> tuple[float, float]:
    value = sc.wofz(complex(x, y))
    return float(value.real), float(value.imag)


FADDEEVA = Spec(
    name="faddeeva",
    description=(
        "Faddeeva function w(z) = exp(-z^2) erfc(-iz) for z = x + iy, y >= 0, "
        "as its real and imaginary parts"
    ),
    inputs=("x", "y"),
    outputs=("re", "im"),
    tolerance=1e-13,
    tolerance_reason=(
        "Each part is judged on its own. In the closed upper half plane both parts are "
        "well defined for that: Re w(x + iy) = (y/pi) * integral of exp(-t^2) / ((x - t)^2 + "
        "y^2) dt is positive (exp(-x^2) on the real axis), and Im w has the sign of x and is "
        "zero only for x = 0, where it is exactly 0. The inputs are exact doubles, so a "
        "careful method loses only rounding, at most x^2 * 2^-53 (about 8e-14 at x = 27) "
        "where Re w is exp(-x^2) near the real axis. 1e-13 as for the other functions. "
        "The lower half plane, where w(z) = 2 exp(-z^2) - w(-z) and both parts pass through "
        "zeros, is not in this dataset"
    ),
    grid_description=(
        "every pair of x in +-{0, 5e-324, 1e-300, 1e-20, 1e-10, 0.01, 0.1, 0.25, 0.5, 1, 1.5, "
        "2, 3, 4, 5, 6, 6.5, 7, 8, 10, 15, 20, 26, 27, 30, 100, 1e3, 1e6, 1e10, 1e20, 1e100, "
        "1e300, the largest double} and y in {0, 5e-324, 1e-300, 1e-20, 1e-10, 1e-5, 0.01, "
        "0.1, 0.25, 0.5, 1, 1.5, 2, 3, 5, 6.5, 7, 10, 30, 100, 1e3, 1e6, 1e10, 1e20, 1e100, "
        "1e300, the largest double}"
    ),
    grid=_faddeeva_grid,
    mpmath_fn=_mp_faddeeva,
    scipy_name="scipy.special.wofz",
    scipy_fn=_sc_faddeeva,
)


# The largest |z|, where w(z) = i/(sqrt(pi) z) (1 + 1/(2 z^2) + ...) is a
# subnormal number (|w| < 4.5e-309 above |z| = 1.27e308): a method that forms
# |z|^2 / x or |z|^2 / y overflows there (draft finding 140). The values
# cross 1.27e308, where |z| itself passes the size at which that denominator
# overflows, and keep both axes and the mirror in x.
_FADDEEVA_HUGE_Y = [
    0.0,
    1e300,
    1e305,
    1e306,
    1e307,
    5e307,
    9e307,
    1e308,
    1.27e308,
    1.3e308,
    1.5e308,
    1.7e308,
    1.7976931348623157e308,
]


def _faddeeva_huge_grid() -> list[tuple[float, float]]:
    positive = [y for y in _FADDEEVA_HUGE_Y if y > 0]
    xs = sorted([0.0] + positive + [-x for x in positive])
    # z = 0 is in faddeeva and is not a large argument.
    return [(x, y) for x in xs for y in _FADDEEVA_HUGE_Y if (x, y) != (0.0, 0.0)]


FADDEEVA_HUGE = Spec(
    name="faddeeva_huge",
    description=(
        "Faddeeva function w(z) = exp(-z^2) erfc(-iz) for z = x + iy, y >= 0, with |z| from "
        "1e300 to the largest double, as its real and imaginary parts"
    ),
    inputs=("x", "y"),
    outputs=("re", "im"),
    tolerance=1e-13,
    tolerance_reason=(
        "As for faddeeva: each part is judged on its own and neither has a zero in the "
        "closed upper half plane except Im w on x = 0, where it is exactly 0. Here w(z) is "
        "i/(sqrt(pi) z) to within a relative 1/|z|^2, so Re w = y / (sqrt(pi) |z|^2) and "
        "Im w = x / (sqrt(pi) |z|^2): a method that scales z before squaring loses only "
        "rounding. Most values are subnormal and are judged relative to the smallest "
        "normal double (docs/conventions.md); the others are near it"
    ),
    grid_description=(
        "every pair of x in +-{0, 1e300, 1e305, 1e306, 1e307, 5e307, 9e307, 1e308, 1.27e308, "
        "1.3e308, 1.5e308, 1.7e308, the largest double} and y in {0, 1e300, 1e305, 1e306, "
        "1e307, 5e307, 9e307, 1e308, 1.27e308, 1.3e308, 1.5e308, 1.7e308, the largest double}, "
        "except z = 0"
    ),
    grid=_faddeeva_huge_grid,
    mpmath_fn=_mp_faddeeva,
    scipy_name="scipy.special.wofz",
    scipy_fn=_sc_faddeeva,
)


# --- Lambert W -------------------------------------------------------------


def _neg_inv_e(offset: mpmath.mpf | int = 0) -> float:
    # The double nearest -1/e + offset (mpmath rounds to nearest, so this does
    # not depend on the platform).
    with mpmath.workdps(60):
        return float(-1 / mpmath.e + offset)


def _below_branch_point(x: float) -> bool:
    # True when the exact double x is below -1/e. 60 digits separate every
    # double from -1/e: the nearest, -0.36787944117144233, is 1.2e-17 below it.
    with mpmath.workdps(60):
        return mpmath.mpf(x) < -1 / mpmath.e


def _lambertw_branch_point_points() -> list[float]:
    # The double nearest -1/e (just below it, so outside the domain), the
    # doubles 1, 2, 3, 4, 8, ..., 1024 steps above it, and the doubles nearest
    # -1/e + 10^-k, where W is close to -1 and its condition number
    # 1/|1 + W| grows without bound.
    nearest = _neg_inv_e()
    steps = []
    x = nearest
    for j in range(1, 1025):
        x = math.nextafter(x, 0.0)
        if j in (1, 2, 3, 4, 8, 16, 64, 256, 1024):
            steps.append(x)
    offsets = [_neg_inv_e(mpmath.mpf(10) ** -k) for k in range(1, 17)]
    return [nearest] + steps + offsets


def _lambertw0_grid() -> list[tuple[float]]:
    # The principal branch W0, real for x >= -1/e: the branch point region,
    # x = -i/64 for i = 1..23 (-23/64 is the last above -1/e), small
    # arguments +-10^-k, decades and subnormals of both signs (W0(x) is close
    # to x there), x = 0..3 step 1/16, 3..15 step 1/4, 10^k for k = 1..20,
    # the decades and the largest double. Five points below -1/e, where W is
    # not real, are tagged pole by the rule.
    small = [float(f"1e-{k}") for k in range(1, 21)]
    tiny = [5e-324, 1e-310, 2.0**-1022]
    negative = [-i / 64 for i in range(1, 24)] + [-x for x in small + _decades()[:30] + tiny]
    positive = (
        [i / 16 for i in range(49)]
        + [i / 4 for i in range(12, 61)]
        + [float(f"1e{k}") for k in range(1, 21)]
        + small
        + _decades()
        + tiny
        + [_MAX_DOUBLE]
    )
    outside = [-0.375, -0.5, -1.0, -1e10, -1e300]
    points = sorted(set(_lambertw_branch_point_points() + negative + positive + outside))
    return [(x,) for x in points]


def _lambertw0_tags(x: float) -> list[str]:
    # W0 is real only for x >= -1/e; below it there is no real value.
    return [POLE] if _below_branch_point(x) else []


def _mp_lambertw0(x: mpmath.mpf) -> mpmath.mpf:
    # mpmath's lambertw (Halley's iteration from the branch point series, the
    # Maclaurin series or the asymptotic expansion, at the working precision
    # plus guard digits). Tested against the defining equation W e^W = x with
    # W >= -1, the series at the branch point and at 0, and the asymptotic
    # expansion. Near the branch point the cancellation in 1 + e x costs up to
    # about 17 of the 50 digits; the 50- and 100-digit agreement confirms it.
    return mpmath.lambertw(x)


def _sc_lambertw_real(x: float, k: int) -> float:
    w = sc.lambertw(x, k)
    # SciPy returns a complex number; a nonzero imaginary part means it has no
    # real value there.
    return float(w.real) if w.imag == 0 else math.nan


def _sc_lambertw0(x: float) -> float:
    return _sc_lambertw_real(x, 0)


def _sc_lambertwm1(x: float) -> float:
    return _sc_lambertw_real(x, -1)


_LAMBERTW_TOLERANCE_REASON = (
    "The input x is an exact double. W is well conditioned away from the branch point "
    "(|x W'(x) / W(x)| = 1/|1 + W(x)| is at most 1 for W >= 0 and for W <= -2, and tends "
    "to 0 as |W| grows) and ill-conditioned in x near x = -1/e, where W = -1 and "
    "1/|1 + W| grows without bound, but that only matters for an inexact x: the quantity "
    "a method needs there, x + 1/e, is within an ulp of exact when -1/e is carried as two "
    "doubles (x + c1 is exact by Sterbenz's lemma, then + c2), and W is close to "
    "-1 + p - p^2/3 with p = sqrt(2 e (x + 1/e)). 1e-13 as for the other functions"
)

LAMBERTW0 = Spec(
    name="lambertw0",
    description="Principal branch W0(x) of the Lambert W function: the w >= -1 with w e^w = x",
    inputs=("x",),
    tolerance=1e-13,
    tolerance_reason=_LAMBERTW_TOLERANCE_REASON,
    grid_description=(
        "the double nearest -1/e (just below -1/e), the doubles 1, 2, 3, 4, 8, 16, 64, 256 and "
        "1024 steps above it and the doubles nearest -1/e + 10^-k for k = 1..16; "
        "x = -i/64 for i = 1..23, +-10^-k for k = 1..20, -10^k for k = -300..-10 step 10, "
        "+-5e-324, +-1e-310, +-2^-1022, x = 0..3 step 1/16, 3..15 step 1/4, 10^k for "
        "k = 1..20 and -300..300 step 10, the largest double; and -0.375, -0.5, -1, -1e10, "
        "-1e300. Points below -1/e (including the double nearest -1/e) are tagged pole: "
        "W0 has no real value there"
    ),
    grid=_lambertw0_grid,
    mpmath_fn=_mp_lambertw0,
    scipy_name="scipy.special.lambertw (k = 0, real part where the imaginary part is 0)",
    scipy_fn=_sc_lambertw0,
    input_tags=_lambertw0_tags,
)


def _lambertwm1_grid() -> list[tuple[float]]:
    # The secondary branch W-1, real for -1/e <= x < 0: the branch point
    # region, x = -i/64 for i = 1..23, -10^-k for k = 1..20, the negative
    # decades down to -1e-300 and the negative subnormals (W-1 is close to
    # ln(-x) - ln(-ln(-x)) there, about -751 at -5e-324). x = 0, where W-1 is
    # -inf, and six points outside the domain are tagged pole by the rule.
    small = [float(f"1e-{k}") for k in range(1, 21)]
    tiny = [5e-324, 1e-310, 2.0**-1022]
    negative = [-i / 64 for i in range(1, 24)] + [-x for x in small + _decades()[:30] + tiny]
    outside = [-0.375, -0.5, -1.0, 0.0, 5e-324, 0.5, 1.0]
    points = sorted(set(_lambertw_branch_point_points() + negative + outside))
    return [(x,) for x in points]


def _lambertwm1_tags(x: float) -> list[str]:
    # W-1 is real only for -1/e <= x < 0, and tends to -inf as x -> 0-.
    return [POLE] if x >= 0 or _below_branch_point(x) else []


def _mp_lambertwm1(x: mpmath.mpf) -> mpmath.mpf:
    # mpmath's lambertw on branch k = -1, real for -1/e <= x < 0; tested like
    # W0 (the defining equation with W <= -1, the branch point series and the
    # expansion for x -> 0-).
    return mpmath.lambertw(x, -1)


LAMBERTWM1 = Spec(
    name="lambertwm1",
    description=(
        "Secondary real branch W-1(x) of the Lambert W function: the w <= -1 with w e^w = x "
        "(-1/e <= x < 0)"
    ),
    inputs=("x",),
    tolerance=1e-13,
    tolerance_reason=_LAMBERTW_TOLERANCE_REASON,
    grid_description=(
        "the double nearest -1/e (just below -1/e), the doubles 1, 2, 3, 4, 8, 16, 64, 256 and "
        "1024 steps above it and the doubles nearest -1/e + 10^-k for k = 1..16; "
        "x = -i/64 for i = 1..23, -10^-k for k = 1..20, -10^k for k = -300..-10 step 10, "
        "-5e-324, -1e-310, -2^-1022; and -0.375, -0.5, -1, 0, 5e-324, 0.5, 1. Points "
        "outside -1/e <= x < 0 are tagged pole: W-1 is -inf at 0 and has no real value "
        "elsewhere"
    ),
    grid=_lambertwm1_grid,
    mpmath_fn=_mp_lambertwm1,
    scipy_name="scipy.special.lambertw (k = -1, real part where the imaginary part is 0)",
    scipy_fn=_sc_lambertwm1,
    input_tags=_lambertwm1_tags,
)


# Moduli of the parts of z on the complex Lambert W grid.
_LAMBERTW_PARTS = [
    5e-324,
    1e-300,
    1e-100,
    1e-20,
    1e-8,
    0.25,
    1.0,
    4.0,
    100.0,
    1e8,
    1e20,
    1e100,
    1e300,
    _MAX_DOUBLE,
]


def _lambertw_in_region(k: int, x: float, y: float) -> bool:
    # The region where both parts of W_k(x + iy) keep one sign, so that each
    # part can be judged by its relative error (tested on a dense sample):
    # - k = 0: Re W0 = 0 only where z = it e^(it) with |t| < pi/2, which has
    #   Re z < 0 and |z| < pi/2; so Re W0 > 0 for Re z >= 0 (z != 0) and for
    #   |z| > pi/2, and Im W0 has the sign of y (0 on the positive real axis).
    # - k = +-1: Re W_k = 0 only where |z| = |Im W_k| < 3 pi, so Re W_k > 0
    #   for |z| > 3 pi, and Im W_k has the sign of k there.
    # The negative real axis is the branch cut (its side depends on the sign
    # of a zero), so it is left out for every k.
    if y == 0 and x < 0:
        return False
    with mpmath.workdps(30):
        r2 = mpmath.mpf(x) ** 2 + mpmath.mpf(y) ** 2
        if k == 0:
            return x >= 0 or r2 > (mpmath.pi / 2) ** 2
        return r2 > (3 * mpmath.pi) ** 2


def _lambertw_grid() -> list[tuple[float, float, float]]:
    values = sorted([0.0] + _LAMBERTW_PARTS + [-v for v in _LAMBERTW_PARTS])
    return [
        (float(k), x, y)
        for k in (-1, 0, 1)
        for x in values
        for y in values
        if _lambertw_in_region(k, x, y)
    ]


def _mp_lambertw(k: mpmath.mpf, x: mpmath.mpf, y: mpmath.mpf) -> tuple[mpmath.mpf, mpmath.mpf]:
    # mpmath's complex lambertw on branch k (Corless et al.'s branches, the
    # same as SciPy's). On the positive real axis W0 is real, so its imaginary
    # part is exactly 0. Elsewhere one part can be far smaller than |W| (Im W0
    # is about y W0'(x) near the real axis, Re W0 about y^2 on the imaginary
    # axis), and the complex iteration carries an absolute error of a few
    # ulps of |W| into each part. Extra digits cover that ratio: each pass
    # adds 20 digits to what the smaller part's size asks for, until it asks
    # for no more (up to about 660 at 5e-324 next to the largest double); the
    # 50- and 100-digit agreement confirms it point by point.
    k = int(k)
    if k == 0 and y == 0 and x >= 0:
        return mpmath.lambertw(x), mpmath.mpf(0)
    extra = 20
    while True:
        with mpmath.extradps(extra):
            w = mpmath.lambertw(mpmath.mpc(x, y), k)
            smaller = min(abs(w.real), abs(w.imag))
            need = int(mpmath.log10(abs(w) / smaller)) + 20
        if need <= extra:
            return +w.real, +w.imag
        extra = need


def _sc_lambertw(k: float, x: float, y: float) -> tuple[float, float]:
    w = sc.lambertw(complex(x, y), int(k))
    return float(w.real), float(w.imag)


LAMBERTW = Spec(
    name="lambertw",
    description=(
        "Lambert W function W_k(z) on branch k = -1, 0, 1 for z = x + iy, as its real and "
        "imaginary parts (the w on branch k with w e^w = z)"
    ),
    inputs=("k", "x", "y"),
    outputs=("re", "im"),
    tolerance=1e-13,
    tolerance_reason=(
        "Each part is judged on its own, and the grid keeps to the region where that is "
        "fair: there Re W > 0, and Im W has the sign of y (k = 0) or of k (k = +-1) and is "
        "zero only on the positive real axis for k = 0, where it is exactly 0. The inputs "
        "are exact doubles and |1 + W| > 1 there (Re W > 0), so W is well "
        "conditioned in z, and the smaller part follows from z without cancellation (for "
        "example Im W0 = y W0'(x) + O(y^2) near the real axis), so a careful method loses "
        "only a few ulps. 1e-13 as for the other functions. Near the branch point -1/e and "
        "around the curves where a part changes sign, both parts pass through zeros; those "
        "points, branches |k| >= 2 and the branch cut are not in this dataset"
    ),
    grid_description=(
        "k = -1, 0, 1 and every pair of x and y in +-{0, 5e-324, 1e-300, 1e-100, 1e-20, "
        "1e-8, 0.25, 1, 4, 100, 1e8, 1e20, 1e100, 1e300, the largest double} in the region "
        "where both parts keep one sign: for k = 0, x >= 0 or |z| > pi/2; for k = +-1, "
        "|z| > 3 pi; never the negative real axis (the branch cut)"
    ),
    grid=_lambertw_grid,
    mpmath_fn=_mp_lambertw,
    scipy_name="scipy.special.lambertw",
    scipy_fn=_sc_lambertw,
)


# --- beta ------------------------------------------------------------------

# Arguments of the complete beta function, all exact doubles: the smallest
# subnormal and tiny decades (B is about 1/a + 1/b there, so it overflows at
# 5e-324), small and moderate values with integers and half-integers (closed
# forms), the overflow edge of Gamma (171.5), and large decades up to the
# largest double, where ln Gamma(a + b) is up to about 1.3e311 and a + b
# rounds when b is much smaller than a.
_BETA_ARGS = (
    5e-324, 1e-300, 1e-100, 1e-20, 1e-10, 1e-5, 0.001, 0.1, 0.25, 0.5, 0.75, 1.0,
    1.5, 2.0, 2.5, 3.0, 4.5, 7.5, 10.0, 20.5, 50.0, 100.0, 171.5, 500.0, 1000.0,
    1e4, 1e5, 1e6, 1e10, 1e15, 1e20, 1e50, 1e100, 1e200, 1e300, 1.7976931348623157e308,
)  # fmt: skip


def _beta_grid() -> list[tuple[float, float]]:
    # B(a, b) = B(b, a), so every unordered pair once, with a <= b.
    return [(a, b) for a, b in itertools.combinations_with_replacement(_BETA_ARGS, 2)]


def _mp_beta(a: mpmath.mpf, b: mpmath.mpf) -> mpmath.mpf:
    # B(a, b) = exp(ln Gamma(a) + ln Gamma(b) - ln Gamma(a + b)) (DLMF 5.12.1)
    # with enough extra digits that the cancellation of the logarithms (up to
    # about 1.3e311 here) and the rounding of a + b cost nothing at the
    # working precision. mpmath.beta forms a + b at the working precision and
    # is wrong for large a and small b: mpmath.beta(1e300, 1) is 1.0 at 50
    # and at 100 digits, not 1e-300 (see the tests).
    s = a + b  # an upper bound for the size check only
    size = s * abs(mpmath.log(s)) + abs(mpmath.log(a)) + abs(mpmath.log(b)) + 1
    extra = max(0, int(mpmath.ceil(mpmath.log10(size)))) + 10
    with mpmath.extradps(extra):
        a, b = +a, +b
        log_beta = mpmath.loggamma(a) + mpmath.loggamma(b) - mpmath.loggamma(a + b)
        return mpmath.exp(log_beta)


BETA = Spec(
    name="beta",
    description="Complete beta function B(a, b) = Gamma(a) Gamma(b) / Gamma(a + b) for a, b > 0",
    inputs=("a", "b"),
    tolerance=1e-13,
    tolerance_reason=(
        "The inputs a and b are exact doubles, and nothing in B(a, b) itself forces a loss "
        "beyond a few ulps of arithmetic: methods exist that never round a + b or subtract "
        "large logarithms (the Lanczos ratio used by Boost's beta, DiDonato and Morris's "
        "algdiv and betaln for a large and b small). The loss of "
        "exp(ln Gamma(a) + ln Gamma(b) - ln Gamma(a + b)), whose logarithms carry an absolute "
        "error of about |ln Gamma(a + b)| times 2^-53 that becomes the relative error of the "
        "result, and of rounding a + b when b is much smaller than a, belongs to that method, "
        "not to the function. 1e-13 as for the other functions. SciPy's beta is within 9.9e-14 "
        "except at 104 points with b from 171.5 to 1e100 and a at most 500, where it reaches "
        "2.2e-9 (B(2.5, 1e6); mpmath.beta, where a + b is exact, confirms mpmath there), and "
        "it is NaN at 7 points where B is 0 (ln B < -1e100): (1e100, 1e200), (1e100, 1e300), "
        "(1e200, 1e300), and a = 1e100, 1e200, 1e300 or the largest double with b the largest "
        "double"
    ),
    grid_description=(
        "a <= b (B is symmetric) with a and b from {5e-324, 1e-300, 1e-100, 1e-20, 1e-10, 1e-5, "
        "0.001, 0.1, 0.25, 0.5, 0.75, 1, 1.5, 2, 2.5, 3, 4.5, 7.5, 10, 20.5, 50, 100, 171.5, "
        "500, 1000, 1e4, 1e5, 1e6, 1e10, 1e15, 1e20, 1e50, 1e100, 1e200, 1e300, the largest "
        "double}: 666 pairs. B is about 1/a + 1/b for tiny a or b, so it is tagged overflow "
        "where a = 5e-324; for large a and b it rounds to 0 or a subnormal"
    ),
    grid=_beta_grid,
    mpmath_fn=_mp_beta,
    scipy_name="scipy.special.beta",
    scipy_fn=sc.beta,
)


# --- betaln ----------------------------------------------------------------


def _mp_betaln(a: mpmath.mpf, b: mpmath.mpf) -> mpmath.mpf:
    # ln B(a, b) = ln Gamma(a) + ln Gamma(b) - ln Gamma(a + b) (DLMF 5.12.1),
    # with the extra digits of _mp_beta, so that the cancellation of the
    # logarithms (up to about 1.3e311 here) and the rounding of a + b cost
    # nothing at the working precision. Its own code (not a call of
    # _mp_beta) so that the beta dataset is unchanged; tested against closed
    # forms, mpmath.beta where a + b is exact, and the asymptotics.
    s = a + b  # an upper bound for the size check only
    size = s * abs(mpmath.log(s)) + abs(mpmath.log(a)) + abs(mpmath.log(b)) + 1
    extra = max(0, int(mpmath.ceil(mpmath.log10(size)))) + 10
    with mpmath.extradps(extra):
        a, b = +a, +b
        return mpmath.loggamma(a) + mpmath.loggamma(b) - mpmath.loggamma(a + b)


BETALN = Spec(
    name="betaln",
    description="Natural logarithm of the complete beta function, ln B(a, b), for a, b > 0",
    inputs=("a", "b"),
    tolerance=2e-13,
    tolerance_reason=(
        "The inputs are exact doubles, and as for beta nothing in ln B(a, b) forces a loss "
        "beyond a few ulps where |ln B| is not small: methods exist that never round a + b or "
        "subtract large logarithms (DiDonato and Morris's betaln, with algdiv for a large and "
        "b small). Subtracting ln Gamma(a + b) from ln Gamma(a) + ln Gamma(b) in doubles "
        "loses about |ln Gamma(a + b)| / |ln B| times 2^-53, which belongs to that method. "
        "Where B is close to 1, ln B is small and its absolute error is at least the relative "
        "error of B itself (ln of a B accurate to a few ulps): on this grid |ln B| is at least "
        "0.00242 (a = 0.25, b = 171.5) apart from B(1, 1) = 1, whose logarithm is exactly 0, "
        "so 4 ulps of B cost up to 4 * 2^-53 / 0.00242 = 1.8e-13 (tested). 2e-13 allows that "
        "and matches gammaln. SciPy's betaln is beyond 2e-13 at 60 points with b from 171.5 to "
        "1e20 (up to 1.4e-9 at a = 0.1, b = 1e6, where it subtracts log-gammas), inf at the 36 "
        "points with a = 5e-324 (it takes the log of an overflowed B) and NaN at 6 points with "
        "a and b both 1e100 or more"
    ),
    grid_description=(
        "the beta grid: a <= b (B is symmetric) with a and b from {5e-324, 1e-300, 1e-100, "
        "1e-20, 1e-10, 1e-5, 0.001, 0.1, 0.25, 0.5, 0.75, 1, 1.5, 2, 2.5, 3, 4.5, 7.5, 10, "
        "20.5, 50, 100, 171.5, 500, 1000, 1e4, 1e5, 1e6, 1e10, 1e15, 1e20, 1e50, 1e100, 1e200, "
        "1e300, the largest double}: 666 pairs. ln B is finite at a = 5e-324 (744.44, where B "
        "itself overflows) and below the most negative double only at a = b = the largest "
        "double (about -2.49e308, tagged overflow)"
    ),
    grid=_beta_grid,
    mpmath_fn=_mp_betaln,
    scipy_name="scipy.special.betaln",
    scipy_fn=sc.betaln,
)


# --- binom -----------------------------------------------------------------

# n for binom(n, k): 0, tiny values on both sides of 0 (binom is about
# n (-1)^(k-1) / k for integer k there, and finding 087's range |n| from
# about 5e-13 to 3.7e-8 is covered), ordinary integers and half-integers,
# large decades where n^k overflows, negative non-integers, and two negative
# integers, where the gamma ratio is undefined (tagged pole).
_BINOMCOEF_N = (
    0.0, 1e-300, 1e-15, 1e-12, 1e-10, 1e-9, 3e-8, 1e-6, 1e-4, 0.01, 0.5, 1.0, 2.0, 2.5,
    3.0, 5.0, 10.0, 10.5, 20.0, 30.25, 100.0, 170.5, 1000.0, 1e5, 1e10, 1e15, 1e20, 1e50,
    1e100, 1e300, -1e-9, -1e-6, -0.5, -2.5, -10.25, -100.5, -1.0, -5.0,
)  # fmt: skip
# k: 0, small non-integers, integers below and above the 20 where SciPy's
# product formula stops, large k, and negative k (1 / Gamma(k + 1) is 0 at
# a negative integer k).
_BINOMCOEF_K = (
    0.0, 0.25, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.75, 5.0, 10.0, 10.5, 19.0, 20.0, 25.0,
    50.5, 100.0, 1000.5, 1e5, -0.5, -1.0, -2.5,
)  # fmt: skip


def _binomcoef_grid() -> list[tuple[float, float]]:
    return list(itertools.product(_BINOMCOEF_N, _BINOMCOEF_K))


def _binomcoef_tags(n: float, k: float) -> list[str]:
    # binom(n, k) = Gamma(n + 1) / (Gamma(k + 1) Gamma(n - k + 1)) is
    # undefined at a negative integer n: Gamma(n + 1) has a pole, and the
    # limit of the ratio depends on the direction in (n, k) (SciPy is NaN).
    return [POLE] if n < 0 and n == math.floor(n) else []


def _mp_binomcoef(n: mpmath.mpf, k: mpmath.mpf) -> mpmath.mpf:
    # mpmath.binomial (the gamma ratio, with its limits where n - k + 1 or
    # k + 1 is a non-positive integer and the result is 0 or a polynomial in
    # n), with enough extra digits that n - k + 1 is exact: log10 of the
    # size of the arguments and of the log-gammas, as for _mp_beta, and the
    # decades below 1 of a tiny n or k, which n - k + 1 must keep (binom is
    # about n / k there for integer k). Tested against the exact product for
    # integer k, the Euler integral, the reflection formula and the
    # expansions for tiny and huge n.
    s = abs(n) + abs(k) + 2
    extra = int(mpmath.ceil(mpmath.log10(s * mpmath.log(s) + 1))) + 10
    for x in (n, k):
        if 0 < abs(x) < 1:
            extra += int(mpmath.ceil(-mpmath.log10(abs(x))))
    with mpmath.extradps(extra):
        return mpmath.binomial(+n, +k)


BINOM = Spec(
    name="binom",
    description=(
        "Binomial coefficient as a function of two real variables, binom(n, k) = "
        "Gamma(n + 1) / (Gamma(k + 1) Gamma(n - k + 1))"
    ),
    inputs=("n", "k"),
    tolerance=1e-13,
    tolerance_reason=(
        "The inputs are exact doubles, and nothing in binom(n, k) itself forces a loss beyond "
        "a few ulps: for integer k the product of k exact-input factors divided by k! (or "
        "n / k times such a product for tiny n), for large n the ratio expansion (DLMF "
        "5.11.13), for large |k| or n - k + 1 < 0 the reflection formula with sin(pi (n - k)) "
        "formed without rounding n - k, and elsewhere a ratio of gamma functions whose "
        "arguments are exact or rounded once at a well-conditioned place. Rounding 1 + n - k "
        "and then taking Gamma of it, or subtracting log-gammas, loses digits that belong to "
        "that method, not to the function. 1e-13 as for beta. SciPy 1.18.1's binom is beyond "
        "1e-13 at 128 points: tiny |n| (1e-12 to 1e-4) with integer k (up to 3.6e-8 at "
        "n = 3e-8, k = 19: its product forms i + n - k as (i + n) - k, which rounds n) or "
        "non-integer k of order 1 (up to 8.4e-10: its large-k expansion, finding 087), n = 1e5 "
        "or 1000 (up to 2.6e-10), k = 1000.5 or 1e5 (up to 4e-10), and a few other points "
        "(up to 2.6e-13)"
    ),
    grid_description=(
        "n in {0, 1e-300, 1e-15, 1e-12, 1e-10, 1e-9, 3e-8, 1e-6, 1e-4, 0.01, 0.5, 1, 2, 2.5, "
        "3, 5, 10, 10.5, 20, 30.25, 100, 170.5, 1000, 1e5, 1e10, 1e15, 1e20, 1e50, 1e100, "
        "1e300, -1e-9, -1e-6, -0.5, -2.5, -10.25, -100.5, -1, -5} x k in {0, 0.25, 0.5, 1, "
        "1.5, 2, 2.5, 3, 3.75, 5, 10, 10.5, 19, 20, 25, 50.5, 100, 1000.5, 1e5, -0.5, -1, "
        "-2.5}: 836 points. n = -1 and -5 (a negative integer) are tagged pole; the result is "
        "exactly 0 where k or n - k is a negative integer (1 / Gamma is 0 there), it "
        "underflows for a few large k or negative k with n = 1e300, and large n with large k "
        "is tagged overflow"
    ),
    grid=_binomcoef_grid,
    mpmath_fn=_mp_binomcoef,
    scipy_name="scipy.special.binom",
    scipy_fn=sc.binom,
    input_tags=_binomcoef_tags,
)


# --- expit, logit (the logistic function and its inverse) ----------------------

# Where expit(x) = 1 / (1 + e^-x) is subnormal: e^-x overflows for x below
# -709.78, and the result rounds to 0 below about -745.13 (draft finding
# 084); the points cross both edges, and the decades and infinities give the
# limits 0 and 1.
_EXPIT_TAIL = (
    -700.0, -705.0, -708.0, -708.5, -709.0, -709.5, -709.78, -709.79, -709.8, -710.0,
    -711.0, -715.0, -720.0, -722.0, -722.5, -725.0, -730.0, -735.0, -740.0, -744.0,
    -745.0, -745.1, -745.13, -745.14, -745.2, -746.0, -750.0, -800.0, -1000.0,
)  # fmt: skip


def _expit_grid() -> list[tuple[float]]:
    # x = -50..50 step 1/4 (exact), where the result moves from about 2e-22
    # to 1 - 2e-22; small arguments, the decades, the subnormal and smallest
    # normal doubles and the largest double, each with its negative; the
    # negative tail above, its mirror, and +-inf.
    bulk = [i / 4 for i in range(-200, 201)]
    small = [float(f"1e-{k}") for k in range(1, 21)]
    tiny = [5e-324, 1e-310, 2.0**-1022]
    positive = small + _decades() + tiny + [_MAX_DOUBLE, math.inf]
    tail = list(_EXPIT_TAIL)
    points = sorted(set(bulk + positive + [-x for x in positive] + tail + [-x for x in tail]))
    return [(x,) for x in points]


def _mp_expit(x: mpmath.mpf) -> mpmath.mpf:
    # 1 / (1 + e^-x), written as e^x / (1 + e^x) for negative x so that no
    # intermediate is huge; tested against (1 + tanh(x / 2)) / 2 at high
    # precision and against e^x - e^(2x) + ... in the far negative tail.
    if x < 0:
        e = mpmath.exp(x)
        return e / (1 + e)
    return 1 / (1 + mpmath.exp(-x))


EXPIT = Spec(
    name="expit",
    description="Logistic sigmoid expit(x) = 1 / (1 + exp(-x))",
    inputs=("x",),
    tolerance=1e-13,
    tolerance_reason=(
        "x is an exact double, and exp of an exact argument is within an ulp or so in any "
        "good libm. For x >= 0 the result is 1 / (1 + e^-x) with 1 + e^-x in [1, 2], so it "
        "adds about two roundings; for x < 0 it is e^x / (1 + e^x) (or 1 / (1 + e^-x) while "
        "e^-x does not overflow), again a few roundings. The condition number |x (1 - "
        "expit(x))| reaches 745 in the tail, but only a method that rounds a quantity "
        "proportional to x would pay it; none is needed. 1e-13 as for the other functions. "
        "Results below 2.2e-308 (x below about -708.4) are judged relative to that number "
        "(conventions)"
    ),
    grid_description=(
        "x = -50..50 step 0.25, 10^-k for k = 1..20, the decades 1e-300..1e300, 5e-324, "
        "1e-310, 2^-1022, the largest double and infinity, each with its negative, and "
        "+-{700, 705, 708, 708.5, 709, 709.5, 709.78, 709.79, 709.8, 710, 711, 715, 720, 722, "
        "722.5, 725, 730, 735, 740, 744, 745, 745.1, 745.13, 745.14, 745.2, 746, 750, 800, "
        "1000}, which cross -709.78 (e^-x overflows below it) and -745.13 (the result rounds "
        "to 0 below it)"
    ),
    grid=_expit_grid,
    mpmath_fn=_mp_expit,
    scipy_name="scipy.special.expit",
    scipy_fn=sc.expit,
)


def _logit_grid() -> list[tuple[float]]:
    # p in [0, 1]: steps of 1/128 (exact) and 1/100; the doubles next to 1/2
    # and 1/2 +- 10^-k, where log(p / (1 - p)) rounds a ratio near 1 (draft
    # finding 142); xsf's switch points 0.3 and 0.65 with their neighbours;
    # small p (logit is about log p) down to 5e-324; the doubles nearest
    # 1 - 10^-k up to 1 - 2^-53; p = 0 and p = 1 are the poles.
    eighths = [i / 128 for i in range(129)]
    hundredths = [i / 100 for i in range(1, 100)]
    near_half = [0.5 - 2.0**-54, 0.5 + 2.0**-53, 0.5 - 2.0**-53, 0.5 + 2.0**-52]
    for k in range(1, 16):
        d = float(f"1e-{k}")
        near_half += [0.5 + d, 0.5 - d, 0.5 + 2.6 * d, 0.5 - 2.6 * d]
    switches = [math.nextafter(s, d) for s in (0.3, 0.65) for d in (0.0, 1.0)]
    small = [float(f"1e-{k}") for k in range(1, 21)] + [
        float(f"1e-{k}") for k in range(30, 301, 10)
    ]
    tiny = [5e-324, 1e-310, 2.0**-1022]
    upper = [1 - float(f"1e-{k}") for k in range(1, 17)] + [1 - 2.0**-53, 1 - 2.0**-52]
    points = sorted(set(eighths + hundredths + near_half + switches + small + tiny + upper))
    return [(p,) for p in points]


def _logit_tags(p: float) -> list[str]:
    # logit is -inf at p = 0 and +inf at p = 1.
    return [POLE] if p in (0.0, 1.0) else []


def _mp_logit(p: mpmath.mpf) -> mpmath.mpf:
    # log(p / (1 - p)). For 1/4 <= p <= 3/4 as 2 atanh(2p - 1): 2p - 1 is
    # exact (Sterbenz's lemma), so nothing cancels near p = 1/2, where the
    # result is as small as 2.2e-16. Elsewhere as log p - log1p(-p), which
    # do not cancel (|logit(p)| > 1.09 there): log1p keeps a tiny p exactly.
    # Tested against log(p / (1 - p)) at 400 digits, where 1 - p is exact.
    if 0.25 <= p <= 0.75:
        return 2 * mpmath.atanh(2 * p - 1)
    return mpmath.log(p) - mpmath.log1p(-p)


LOGIT = Spec(
    name="logit",
    description="Logit, the inverse of the logistic sigmoid: logit(p) = log(p / (1 - p)), 0 <= p <= 1",
    inputs=("p",),
    tolerance=1e-13,
    tolerance_reason=(
        "p is an exact double. 1 - p is exact for p >= 1/2 and 2p - 1 is exact for p >= 1/4 "
        "(Sterbenz's lemma), so log(p / (1 - p)) away from 1/2 and log1p(2p - 1) - "
        "log1p(1 - 2p) near it lose only a few roundings; SciPy's logit does this and is "
        "within about an ulp. The condition number 1 / ((1 - p) |logit(p)|) grows without "
        "bound near p = 1/2, but that only matters for an inexact p: the owner decided in "
        "part 72 (2026-12-12, 'Overrule all three') that no condition-number allowance "
        "covers an avoidable loss here. 1e-13 as for the other functions"
    ),
    grid_description=(
        "p = i/128 for i = 0..128 and i/100 for i = 1..99; 1/2 - 2^-54, 1/2 +- 2^-53, "
        "1/2 + 2^-52 and 1/2 +- d, 1/2 +- 2.6 d for d = 10^-k, k = 1..15; the doubles next "
        "to 0.3 and 0.65 on both sides; 10^-k for k = 1..20 and 30..300 step 10, 5e-324, "
        "1e-310 and 2^-1022; the doubles nearest 1 - 10^-k for k = 1..16, 1 - 2^-53 and "
        "1 - 2^-52. p = 0 and p = 1 are tagged pole (-inf and +inf)"
    ),
    grid=_logit_grid,
    mpmath_fn=_mp_logit,
    scipy_name="scipy.special.logit",
    scipy_fn=sc.logit,
    input_tags=_logit_tags,
)


# --- inv_boxcox (the inverse Box-Cox transformation) --------------------------

# lambda: 0 (the limit e^y), subnormal values (draft finding 134), the
# smallest normal double, decades and ordinary values, each with its
# negative. y: 0, tiny and ordinary values up to 100, each with its
# negative; |y| <= 100 keeps |log of the result| about 100 or less (see the
# tolerance).
_INV_BOXCOX_LAMBDA = (
    5e-324, 1e-320, 1e-310, 2.2250738585072014e-308, 1e-300, 1e-200, 1e-100, 1e-50, 1e-20,
    1e-12, 1e-8, 1e-4, 0.01, 0.1, 0.25, 0.5, 1.0, 2.0, 3.0, 10.0,
)  # fmt: skip
_INV_BOXCOX_Y = (
    5e-324, 1e-300, 1e-100, 1e-20, 1e-8, 1e-4, 0.1, 0.3, 0.5, 1.0, 1.1, 2.0, 5.55, 10.0,
    50.0, 100.0,
)  # fmt: skip


def _inv_boxcox_grid() -> list[tuple[float, float]]:
    # Every pair (y, lambda) with 1 + lambda y > 0 (decided exactly): where
    # 1 + lambda y <= 0 the result is undefined or an endpoint (0 or inf),
    # and SciPy returns NaN for 1 + lambda y < 0.
    lambdas = [0.0] + [s * v for v in _INV_BOXCOX_LAMBDA for s in (1.0, -1.0)]
    ys = [0.0] + [s * v for v in _INV_BOXCOX_Y for s in (1.0, -1.0)]
    return [
        (y, lam)
        for y in sorted(ys)
        for lam in sorted(lambdas)
        if 1 + Fraction(lam) * Fraction(y) > 0
    ]


def _mp_inv_boxcox(y: mpmath.mpf, lam: mpmath.mpf) -> mpmath.mpf:
    # (1 + lambda y)^(1/lambda) = exp(log1p(lambda y) / lambda), e^y at
    # lambda = 0, its limit (Box and Cox 1964). log1p keeps a tiny
    # lambda y; the product of two doubles is exact here for all but the
    # smallest products, which are rounded at 50 digits. Tested against
    # (1 + lambda y)^(1/lambda) at 3,000 bits and the series
    # exp(y - lambda y^2 / 2 + lambda^2 y^3 / 3 - ...).
    if lam == 0:
        return mpmath.exp(y)
    return mpmath.exp(mpmath.log1p(lam * y) / lam)


INV_BOXCOX = Spec(
    name="inv_boxcox",
    description=(
        "Inverse Box-Cox transformation inv_boxcox(y, lambda) = (1 + lambda y)^(1/lambda), "
        "exp(y) at lambda = 0, where 1 + lambda y > 0"
    ),
    inputs=("y", "lmbda"),
    tolerance=1e-13,
    tolerance_reason=(
        "y and lambda are exact doubles. With E = log1p(lambda y) / lambda the result is e^E; "
        "a sound evaluation rounds lambda y, log1p and the quotient once each, and exp "
        "amplifies an absolute error in E into the same relative error in the result, so its "
        "error is about (3|E| + |y / (1 + lambda y)| + 2) 2^-53, where |y / (1 + lambda y)| "
        "is the condition number of log1p(lambda y) / lambda with respect to the rounding of "
        "lambda y. On the grid |E| is at most 100.5 and that bound at most 4.5e-14 (tested). "
        "For subnormal lambda the product lambda y keeps only a few bits, which a sound "
        "method avoids with the series y (1 - lambda y / 2 + ...) for tiny lambda y; that loss "
        "belongs to the method. 1e-13 as for the other functions"
    ),
    grid_description=(
        "y in {0} and +-{5e-324, 1e-300, 1e-100, 1e-20, 1e-8, 1e-4, 0.1, 0.3, 0.5, 1, 1.1, 2, "
        "5.55, 10, 50, 100} x lambda in {0} and +-{5e-324, 1e-320, 1e-310, 2^-1022, 1e-300, "
        "1e-200, 1e-100, 1e-50, 1e-20, 1e-12, 1e-8, 1e-4, 0.01, 0.1, 0.25, 0.5, 1, 2, 3, 10}, "
        "keeping the pairs with 1 + lambda y > 0 (computed exactly)"
    ),
    grid=_inv_boxcox_grid,
    mpmath_fn=_mp_inv_boxcox,
    scipy_name="scipy.special.inv_boxcox",
    scipy_fn=sc.inv_boxcox,
)


# --- logsumexp ----------------------------------------------------------------

# The bound on a sound evaluation's rounding error that a grid point may have,
# in units of 2^-53 (see LOGSUMEXP's tolerance).
_LOGSUMEXP_LOSS = 400


def _logsumexp_loss(x: tuple[float, ...]) -> float:
    """Rounding error of a sound evaluation of logsumexp, in units of 2^-53
    of the result: max + log m + log1p(s / m), where m counts the largest
    element and s = sum of exp(x_i - max) over the others."""
    finite = [v for v in x if math.isfinite(v)]
    if not finite or math.inf in x:
        return 0.0
    with mpmath.workdps(30):
        top = max(finite)
        m = finite.count(top)
        shifts = [mpmath.mpf(v) - top for v in finite if v != top]
        s = mpmath.fsum(mpmath.exp(d) for d in shifts) / m
        # each term: the rounded shift (|d|), exp and its place in the sum;
        # log1p turns the absolute error in s into error / (1 + s).
        s_err = mpmath.fsum(mpmath.exp(d) * (abs(d) + 2 + len(shifts)) for d in shifts) / m
        part, count = mpmath.log1p(s), mpmath.log(m)
        err = s_err / (1 + s) + 2 * part + 2 * count + (part + count)
        total = part + count + top
        if err == 0:  # one element, up to elements -inf: nothing is rounded
            return 0.0
        return float(err / abs(total)) + 1 if total else math.inf


def _logsumexp_grid() -> list[tuple]:
    # One element; two elements max and max + d, in both orders, over the
    # range of d in which exp(d) matters (it rounds away below about -37 next
    # to 1, but not when max = 0, and underflows below -745); more elements:
    # ramps, equal elements, repeated maxima, decimals; infinities. Points
    # whose result nearly cancels (max against log m + log1p(s / m)) beyond
    # _LOGSUMEXP_LOSS are left out.
    singles = [0.0, 1.0, -1.0, 0.1, -745.5, 709.5, 1e-300, 5e-324, 1e300, -1e300, _MAX_DOUBLE]
    tops = [0.0, 1.0, -1.0, 0.1, -0.7, 710.0, -750.0, 1e5, -1e5, 1e300, -1e300, _MAX_DOUBLE]
    drops = [0.0, 1e-10, 0.001, 0.5, 1.0, 5.0, 30.0, 36.5, 40.0, 100.0, 700.0, 740.0, 800.0]
    vectors: list[tuple[float, ...]] = [(v,) for v in singles]
    for top in tops:
        for d in drops:
            vectors += [(top, top - d), (top - d, top)]
    for n in (3, 10, 33, 100):
        ramp = tuple(float(i) for i in range(n))
        decimals = tuple(((104729 * k + 17) % 997 - 500) / 100 for k in range(n))
        for shift in (0.0, 1000.0, -1000.0):
            vectors.append(tuple(v + shift for v in ramp))
            vectors.append(tuple(shift - v for v in ramp))
            vectors.append(tuple(v + shift for v in decimals))
            vectors.append((shift + 0.25,) * n)
        vectors.append(tuple(-v * v for v in ramp))
        vectors.append((2.5, -1.0) * (n // 2) + (2.5,))
    inf = math.inf
    vectors += [
        (inf,), (-inf,), (-inf, -inf), (inf, 0.0), (0.0, inf), (inf, -inf), (inf, inf),
        (-inf, 0.0), (-inf, 1.5, -inf, 1.0), (3.0, -inf), (-1e300, -inf, -1e300),
    ]  # fmt: skip
    grid = []
    for v in dict.fromkeys(vectors):
        if _logsumexp_loss(v) <= _LOGSUMEXP_LOSS:
            grid.append((v,))
    return grid


def _mp_logsumexp(x: list[mpmath.mpf]) -> mpmath.mpf:
    # log(sum exp(x_i)) = max + log m + log1p(s / m), with m the count of the
    # maximum and s = sum of exp(x_i - max) over the rest: log1p keeps a
    # tiny s. Tested against log(fsum(exp(x_i))) at 2,000 digits.
    top = max(x)
    if mpmath.isinf(top):
        return top
    m = sum(1 for v in x if v == top)
    s = mpmath.fsum(mpmath.exp(v - top) for v in x if v != top)
    return mpmath.log1p(s / m) + mpmath.log(m) + top


def _sc_logsumexp(x: list[float]) -> float:
    return float(sc.logsumexp(np.array(x)))


LOGSUMEXP = Spec(
    name="logsumexp",
    description="logsumexp(x) = log(sum_i exp(x_i)) of a vector x, without overflow",
    inputs=("x",),
    tolerance=1e-13,
    tolerance_reason=(
        "With max the largest element, m its count and s the sum of exp(x_i - max) over the "
        "others, the result is max + log m + log1p(s / m). The elements are exact doubles; a "
        "sound evaluation rounds the shifts, the exponentials, the sum, the logarithms and "
        "two additions, and its error against the result, computed for every point, is at "
        "most 400 2^-53 = 4.4e-14 on the grid (tested). Points where max nearly cancels "
        "log m + log1p(s / m) are left out by that rule: there the sum of the rounded "
        "exponentials is close to 1 and its rounding alone can exceed any fixed relative "
        "error. 1e-13 as for the other functions"
    ),
    grid_description=(
        "one element: 0, +-1, 0.1, -745.5, 709.5, 1e-300, 5e-324, +-1e300, the largest double; "
        "two elements t and t - d in both orders, t in {0, +-1, 0.1, -0.7, 710, -750, +-1e5, "
        "+-1e300, the largest double}, d in {0, 1e-10, 0.001, 0.5, 1, 5, 30, 36.5, 40, 100, "
        "700, 740, 800}; n = 3, 10, 33 and 100 elements: the ramps 0..n-1 and 0..-(n-1), "
        "decimals ((104729 k + 17) mod 997 - 500) / 100 and n equal elements 0.25, each shifted "
        "by 0 and +-1000, the squares -k^2, and 2.5 and -1 in turn; vectors with elements "
        "+-inf (+inf if any element is, -inf if all are -inf). Left out: points where a sound "
        "evaluation can lose more than 400 2^-53 to cancellation (computed)"
    ),
    grid=_logsumexp_grid,
    mpmath_fn=_mp_logsumexp,
    scipy_name="scipy.special.logsumexp",
    scipy_fn=_sc_logsumexp,
)


# --- comb (exact integers) ------------------------------------------------------

_U64_MAX = 2**64 - 1


def _comb_max_n(k: int) -> int:
    """The largest n <= 2^53 (exact as a double) whose C(n, k) fits in 64 bits."""
    lo, hi = k, 2**53
    while lo < hi:
        mid = (lo + hi + 1) // 2
        # C(n, k) >= (n / k)^k: skip the huge products
        fits = k * (math.log2(mid) - math.log2(k)) < 70 and math.comb(mid, k) <= _U64_MAX
        lo, hi = (mid, hi) if fits else (lo, mid - 1)
    return lo


def _comb_grid() -> list[tuple[float, float]]:
    # Every k for n = 0..67, the n up to which every C(n, k) fits in 64 bits;
    # k > n (0 by definition); for k = 1..33 the largest n that fits and
    # n - 1, with k and with n - k, where a product formed before its
    # division overflows although the result fits.
    points = [(n, k) for n in range(68) for k in range(n + 1)]
    points += [(n, k) for n in (0, 1, 5, 67) for k in (n + 1, n + 100)]
    for k in range(1, 34):
        top = _comb_max_n(k)
        for n in (top - 1, top):
            points += [(n, k), (n, n - k)]
    points += [(2**53, 0), (2**53, 2**53)]
    return [(float(n), float(k)) for n, k in sorted(set(points))]


def _limbs(c: int) -> list[int]:
    # A 64-bit integer as its high and low 32 bits, both exact as doubles.
    return [c >> 32, c & 0xFFFFFFFF]


def _mp_comb(n: mpmath.mpf, k: mpmath.mpf) -> list[mpmath.mpf]:
    # Exact integer arithmetic (math.comb); tested against Pascal's rule and
    # the product formula in rational arithmetic.
    return [mpmath.mpf(v) for v in _limbs(math.comb(int(n), int(k)))]


def _sc_comb(n: float, k: float) -> list[int]:
    return _limbs(int(sc.comb(int(n), int(k), exact=True)))


COMB = Spec(
    name="comb",
    description=(
        "Number of combinations C(n, k) = n! / (k! (n - k)!) as an exact integer, 0 for k > n, "
        "where it fits in 64 bits. Output: the integer c split into [floor(c / 2^32), "
        "c mod 2^32], both exact as doubles"
    ),
    inputs=("n", "k"),
    outputs=("c",),
    exact_outputs=("c",),
    tolerance=1e-13,
    tolerance_reason=(
        "Not used: the output is an exact integer and every comparison is exact (rule C, exact "
        "outputs)"
    ),
    grid_description=(
        "every k = 0..n for n = 0..67 (every C(n, k) fits in 64 bits up to n = 67); k = n + 1 "
        "and n + 100 for n in {0, 1, 5, 67}; for k = 1..33 the largest n <= 2^53 with "
        "C(n, k) < 2^64 and the n before it, each with k and n - k; n = 2^53 with k = 0 and n"
    ),
    grid=_comb_grid,
    mpmath_fn=_mp_comb,
    scipy_name="scipy.special.comb (exact=True)",
    scipy_fn=_sc_comb,
)


# --- factorial --------------------------------------------------------------------


def _factorial_grid() -> list[tuple[float]]:
    # Every n through the overflow edge (170! is the last finite one), then a
    # few larger n.
    return [(float(n),) for n in [*range(181), 200, 500, 1000, 10**4, 10**6, 10**9, 2**53]]


def _mp_factorial(n: mpmath.mpf) -> mpmath.mpf:
    # mpmath's gamma function; tested against the exact integer n!.
    return mpmath.factorial(n)


def _sc_factorial(n: float) -> float:
    return float(sc.factorial(int(n), exact=False))


FACTORIAL = Spec(
    name="factorial",
    description="Factorial n! of a whole number n >= 0, in floating point",
    inputs=("n",),
    tolerance=1e-13,
    tolerance_reason=(
        "n is exact. The product 1 * 2 * ... * n rounds at most n - 1 <= 169 times up to the "
        "overflow edge, 1.9e-14 in all, and the gamma function at n + 1 is held to 1e-13 in "
        "this repository (dataset gamma) for the same range; 1e-13 as there"
    ),
    grid_description=(
        "n = 0..180 (171! is the first beyond the largest double), 200, 500, 1e3, 1e4, 1e6, "
        "1e9 and 2^53"
    ),
    grid=_factorial_grid,
    mpmath_fn=_mp_factorial,
    scipy_name="scipy.special.factorial (exact=False)",
    scipy_fn=_sc_factorial,
)


# --- xlogy and entr -----------------------------------------------------------------

_XLOGY_X = (
    5e-324, 1e-310, 2.0**-1022, 1e-300, 1e-100, 1e-10, 0.3, 1.0, 2.5, 100.0, 1e10, 1e100,
    1e300, 1e306, _MAX_DOUBLE,
)  # fmt: skip
_XLOGY_Y = (
    0.0, 5e-324, 1e-310, 2.0**-1022, 1e-300, 1e-100, 1e-10, 0.1, 0.5, 0.75, 0.9, 0.99,
    1 - 1e-5, 1 - 1e-10, 1 - 2.0**-53, 1.0, 1 + 2.0**-52, 1 + 1e-10, 1 + 1e-5, 1.01, 1.5, 2.0,
    3.0, 10.0, 1e10, 1e100, 1e300, _MAX_DOUBLE, math.inf,
)  # fmt: skip


def _xlogy_grid() -> list[tuple[float, float]]:
    # x in {0} and +-_XLOGY_X times y, plus y = -1, where log y is undefined
    # but 0 log y is 0 by definition.
    xs = sorted([0.0] + [s * v for v in _XLOGY_X for s in (1.0, -1.0)])
    return [(x, y) for x in xs for y in (-1.0, *_XLOGY_Y)]


def _xlogy_tags(x: float, y: float) -> list[str]:
    # For x != 0: log y is undefined for y < 0 and has a pole at y = 0.
    return [POLE] if x != 0 and y <= 0 else []


def _mp_xlogy(x: mpmath.mpf, y: mpmath.mpf) -> mpmath.mpf:
    # x log y, and 0 at x = 0 for every y (SciPy's definition). Tested against
    # x times 2 atanh((y - 1) / (y + 1)).
    return mpmath.mpf(0) if x == 0 else x * mpmath.log(y)


XLOGY = Spec(
    name="xlogy",
    description="xlogy(x, y) = x log(y), and 0 for x = 0 whatever y is",
    inputs=("x", "y"),
    tolerance=1e-13,
    tolerance_reason=(
        "x and y are exact doubles; log of an exact argument is within an ulp or so in any "
        "good libm, also next to y = 1, and the product rounds once more. The condition "
        "number 1 / |log y| grows without bound near y = 1, but only an inexact y would pay "
        "it. 1e-13 as for the other functions"
    ),
    grid_description=(
        "x in {0} and +-{5e-324, 1e-310, 2^-1022, 1e-300, 1e-100, 1e-10, 0.3, 1, 2.5, 100, "
        "1e10, 1e100, 1e300, 1e306, the largest double} x y in {-1, 0, 5e-324, 1e-310, "
        "2^-1022, 1e-300, 1e-100, 1e-10, 0.1, 0.5, 0.75, 0.9, 0.99, 1 - 1e-5, 1 - 1e-10, "
        "1 - 2^-53, 1, 1 + 2^-52, 1 + 1e-10, 1 + 1e-5, 1.01, 1.5, 2, 3, 10, 1e10, 1e100, 1e300, "
        "the largest double, inf}. For x != 0, y = -1 (undefined) and y = 0 (infinite) are "
        "tagged pole"
    ),
    grid=_xlogy_grid,
    mpmath_fn=_mp_xlogy,
    scipy_name="scipy.special.xlogy",
    scipy_fn=sc.xlogy,
    input_tags=_xlogy_tags,
)


def _entr_grid() -> list[tuple[float]]:
    # 0, the bulk in steps of 1/64, small x down to the smallest double, the
    # doubles next to 1 (a simple zero), large x across the overflow edge
    # (x log x passes the largest double near 2.56e305), and negative x.
    bulk = [i / 64 for i in range(257)]
    small = [float(f"1e-{k}") for k in range(1, 21)]
    near_one = [1 + s * float(f"1e-{k}") for k in range(2, 16) for s in (1, -1)]
    near_one += [1 - 2.0**-53, 1 + 2.0**-52]
    large = [5.0, 10.0, 100.0, 2.5e305, 2.55e305, 2.56e305, 2.6e305, 1e306, _MAX_DOUBLE, math.inf]
    tiny = [5e-324, 1e-323, 1e-310, 2.0**-1022]
    negative = [-5e-324, -1e-10, -1.0, -1e300, -math.inf]
    return [
        (x,) for x in sorted(set(bulk + small + near_one + large + tiny + negative + _decades()))
    ]


def _mp_entr(x: mpmath.mpf) -> mpmath.mpf:
    # -x log x for x > 0, 0 at 0, -inf below 0 (the definition). Tested
    # against x times 2 atanh((1 - x) / (1 + x)).
    if x < 0:
        return -mpmath.inf
    return mpmath.mpf(0) if x == 0 else -x * mpmath.log(x)


ENTR = Spec(
    name="entr",
    description=(
        "Elementwise entropy entr(x) = -x log(x) for x > 0, 0 at x = 0 and -inf for x < 0 (by "
        "definition)"
    ),
    inputs=("x",),
    tolerance=1e-13,
    tolerance_reason=(
        "x is an exact double; log of an exact argument is within an ulp or so in any good "
        "libm, also next to x = 1, and the product rounds once more. 1e-13 as for the other "
        "functions"
    ),
    grid_description=(
        "x = 0..4 step 1/64, 10^-k for k = 1..20, 1 +- 10^-k for k = 2..15, 1 - 2^-53, "
        "1 + 2^-52, 5, 10, 100, 10^k for k = -300..300 step 10, 5e-324, 1e-323, 1e-310, "
        "2^-1022, {2.5, 2.55, 2.56, 2.6} x 1e305 (x log x overflows near 2.56e305), 1e306, the "
        "largest double and inf; -5e-324, -1e-10, -1, -1e300 and -inf (-inf by definition, "
        "tagged overflow)"
    ),
    grid=_entr_grid,
    mpmath_fn=_mp_entr,
    scipy_name="scipy.special.entr",
    scipy_fn=sc.entr,
)


# --- ellipk ------------------------------------------------------------------------


def _ellipk_grid() -> list[tuple[float]]:
    # m = 0..1 in steps of 1/64; the multiples of 0.05 and their neighbours,
    # where the crate switches between polynomials; m next to 1, where K
    # grows like log(16 / (1 - m)) / 2; tiny m of both signs; negative m out
    # to -inf, where K falls like log(-16 m) / (2 sqrt(-m)).
    bulk = [i / 64 for i in range(65)]
    steps = [i / 20 for i in range(1, 20)]
    steps += [math.nextafter(s, d) for s in steps for d in (0.0, 1.0)]
    upper = [1 - float(f"1e-{k}") for k in range(2, 17)] + [1 - 2.0**-53, 1 - 2.0**-52]
    tiny = [float(f"1e-{k}") for k in range(2, 21)] + [5e-324, 1e-310, 2.0**-1022, 1e-300, 1e-100]
    negative = [i / 4 for i in range(1, 41)] + [float(f"1e{k}") for k in range(2, 17)]
    negative += [d for d in _decades() if d > 1e16] + [_MAX_DOUBLE, math.inf]
    points = set(bulk + steps + upper + tiny + [-m for m in tiny + negative])
    return [(m,) for m in sorted(points)]


def _ellipk_tags(m: float) -> list[str]:
    return [POLE] if m == 1 else []


def _mp_ellipk(m: mpmath.mpf) -> mpmath.mpf:
    # mpmath's ellipk (the AGM); K(-inf) = 0. Tested against
    # (pi / 2) 2F1(1/2, 1/2; 1; m), the integral DLMF 19.2.8 and the
    # logarithmic expansion next to m = 1.
    return mpmath.mpf(0) if mpmath.isinf(m) else mpmath.ellipk(m)


ELLIPK = Spec(
    name="ellipk",
    description=(
        "Complete elliptic integral of the first kind K(m) = integral from 0 to pi/2 of "
        "(1 - m sin(t)^2)^(-1/2) dt, parameter m <= 1"
    ),
    inputs=("m",),
    tolerance=1e-13,
    tolerance_reason=(
        "m is an exact double and 1 - m is exact for m >= 1/2 (Sterbenz's lemma), so the "
        "logarithmic growth next to m = 1 costs nothing; elsewhere rounding 1 - m moves "
        "K by at most half an ulp of it (|(1 - m) K'(m) / K(m)| <= 1/2, tested), and the AGM "
        "converges without cancellation. 1e-13 as for the other functions"
    ),
    grid_description=(
        "m = i/64 for i = 0..64 (m = 1 is tagged pole: +inf), i/20 for i = 1..19 with the "
        "doubles next to each, 1 - 10^-k for k = 2..16, 1 - 2^-53, 1 - 2^-52, +-10^-k for "
        "k = 2..20, +-{1e-100, 1e-300, 2^-1022, 1e-310, 5e-324}, -1/4..-10 step 1/4, -10^k for "
        "k = 2..16 and 20..300 step 10, minus the largest double and -inf (K = 0). m > 1, where "
        "K is complex, is left out"
    ),
    grid=_ellipk_grid,
    mpmath_fn=_mp_ellipk,
    scipy_name="scipy.special.ellipk",
    scipy_fn=sc.ellipk,
    input_tags=_ellipk_tags,
)


# --- hyp2f1 --------------------------------------------------------------------------

# The bound on a sound evaluation's rounding error that a grid point may have,
# in units of 2^-53 (see HYP2F1's tolerance).
_HYP2F1_LOSS = 400
_HYP2F1_AB = (-3.0, -0.5, 0.25, 0.5, 1.0, 1.7, 3.0, 8.0)
_HYP2F1_C = (-1.5, 0.5, 1.0, 1.0000001, 2.0, 3.5, 6.7, 15.0)
_HYP2F1_Z = (
    -1e6, -100.0, -10.0, -2.5, -1.0, -0.9, -0.5, -0.1, -1e-10, 0.0, 1e-10, 0.1, 0.3, 0.5, 0.7,
    0.85, 0.9, 0.95, 0.99, 0.999, 1 - 1e-6, 1.0,
)  # fmt: skip


def _nonpositive_integer(v) -> bool:
    return v <= 0 and v == int(v)


def _hyp2f1_series(a, b, c, x) -> tuple[mpmath.mpf, mpmath.mpf]:
    """The Maclaurin series (DLMF 15.2.1) and its rounding error in units of
    2^-53: term k is a product of about 3k rounded factors."""
    total, loss, term, k = mpmath.mpf(1), mpmath.mpf(1), mpmath.mpf(1), 0
    while term and (k < 30 or abs(term) * (k + 1) > mpmath.eps * loss):
        term *= (a + k) * (b + k) / ((c + k) * (k + 1)) * x
        k += 1
        total += term
        loss += (3 * k + 1) * abs(term)
    return total, loss


# Rounding of a product of four gamma functions and a power, in units of
# 2^-53: a good double-precision gamma is within a few ulps.
_HYP2F1_GAMMAS = 40


def _hyp2f1_near_one(a, b, c, w) -> tuple[mpmath.mpf, mpmath.mpf]:
    """F(a, b; c; 1 - w) for 0 < w < 1 and c > 0 through series in w, with its
    rounding error: DLMF 15.8.4, or 15.8.10 where c - a - b is an integer
    m >= 0 (after Euler's transformation 15.8.1 for m < 0)."""
    s = c - a - b
    rg = mpmath.rgamma
    if s != mpmath.nint(s):
        f1, e1 = _hyp2f1_series(a, b, 1 - s, w)
        f2, e2 = _hyp2f1_series(c - a, c - b, 1 + s, w)
        g1 = mpmath.gamma(c) * mpmath.gamma(s) * rg(c - a) * rg(c - b)
        g2 = mpmath.gamma(c) * mpmath.gamma(-s) * rg(a) * rg(b) * w**s
        loss = abs(g1) * (e1 + _HYP2F1_GAMMAS * abs(f1)) + abs(g2) * (e2 + _HYP2F1_GAMMAS * abs(f2))
        return g1 * f1 + g2 * f2, loss
    if s < 0:
        value, loss = _hyp2f1_near_one(c - a, c - b, c, w)
        return w**s * value, w**s * loss
    m = int(s)
    head = head_abs = mpmath.mpf(0)
    for k in range(m):
        t = mpmath.rf(a, k) * mpmath.rf(b, k) * mpmath.factorial(m - k - 1) / mpmath.factorial(k)
        head += t * (-w) ** k
        head_abs += abs(t) * w**k * (3 * k + 1)
    g1 = mpmath.gamma(c) * rg(a + m) * rg(b + m)
    g2 = -mpmath.gamma(c) * rg(a) * rg(b) * (-w) ** m
    tail = tail_abs = mpmath.mpf(0)
    if g2:
        k, t = 0, 1 / mpmath.factorial(m)
        while k < 30 or abs(t) * (k + 1) > mpmath.eps * tail_abs:
            logs = [mpmath.log(w), -mpmath.psi(0, k + 1), -mpmath.psi(0, k + m + 1)]
            logs += [mpmath.psi(0, a + k + m), mpmath.psi(0, b + k + m)]
            tail += t * mpmath.fsum(logs)
            tail_abs += abs(t) * (3 * k + 2) * mpmath.fsum(abs(v) for v in logs)
            t *= (a + m + k) * (b + m + k) / ((k + 1) * (k + m + 1)) * w
            k += 1
    loss = abs(g1) * (head_abs + _HYP2F1_GAMMAS * abs(head))
    loss += abs(g2) * (tail_abs + _HYP2F1_GAMMAS * abs(tail))
    return g1 * head + g2 * tail, loss


def _hyp2f1_routes(a, b, c, z) -> list[tuple[mpmath.mpf, mpmath.mpf]]:
    """F(a, b; c; z) for z < 1 by the standard transformations that apply,
    each with its rounding error in units of 2^-53 (absolute)."""
    routes = []
    if abs(z) <= 0.9 or _nonpositive_integer(a) or _nonpositive_integer(b):
        routes.append(_hyp2f1_series(a, b, c, z))
    if z < 0:
        # Pfaff's transformations (DLMF 15.8.1) to 0 < z / (z - 1) < 1
        for p, q in ((a, b), (b, a)):
            factor = (1 - z) ** (-p)
            extra = abs(p) * (1 + mpmath.log(1 - z))
            for value, loss in _hyp2f1_routes(p, c - q, c, z / (z - 1)):
                routes.append((factor * value, factor * (loss + extra * abs(value))))
        return routes
    if 0 < z <= 0.9:
        s = c - a - b
        value, loss = _hyp2f1_series(c - a, c - b, c, z)  # Euler, DLMF 15.8.1
        factor = (1 - z) ** s
        routes.append((factor * value, factor * (loss + (1 + abs(s)) * abs(value))))
    if 0.5 <= z < 1 and c > 0:
        routes.append(_hyp2f1_near_one(a, b, c, 1 - z))
    return routes


def _hyp2f1_loss(a: float, b: float, c: float, z: float) -> float:
    """The smallest rounding error among the standard transformations, in
    units of 2^-53 of the result, plus the condition number in z (rounding
    1 - z or z / (z - 1)). c = 1.0000001 uses the loss at c = 1: a method
    that pairs the two series of DLMF 15.8.4 is as accurate next to an
    integer c - a - b as at it (Michel and Stoitsov 2008)."""
    with mpmath.workdps(30):
        a, b, z = mpmath.mpf(a), mpmath.mpf(b), mpmath.mpf(z)
        c = mpmath.mpf(1) if c == 1.0000001 else mpmath.mpf(c)
        polynomial = _nonpositive_integer(a) or _nonpositive_integer(b)
        if z == 0 or (z == 1 and not polynomial):
            return float(_HYP2F1_GAMMAS)  # 1, or Gauss's theorem DLMF 15.4.20
        routes = _hyp2f1_routes(a, b, c, z)
        value, loss = min(routes, key=lambda r: r[1], default=(0, 0))
        if not value:
            return math.inf
        slope = z * a * b / c * mpmath.hyp2f1(a + 1, b + 1, c + 1, z, zeroprec=1000)
        return float((loss + abs(slope)) / abs(value))


def _hyp2f1_grid() -> list[tuple[float, float, float, float]]:
    # Every unordered pair {a, b}, listed as (a, b) and (b, a) in turn, with
    # every c and z, keeping the points where a sound evaluation loses at
    # most _HYP2F1_LOSS.
    pairs = [(a, b) for i, a in enumerate(_HYP2F1_AB) for b in _HYP2F1_AB[i:]]
    pairs = [(b, a) if i % 2 else (a, b) for i, (a, b) in enumerate(pairs)]
    return [
        (a, b, c, z)
        for a, b in pairs
        for c in _HYP2F1_C
        for z in _HYP2F1_Z
        if _hyp2f1_tags(a, b, c, z) or _hyp2f1_loss(a, b, c, z) <= _HYP2F1_LOSS
    ]


def _hyp2f1_tags(a: float, b: float, c: float, z: float) -> list[str]:
    # At z = 1 the function is infinite for c - a - b <= 0 (DLMF 15.4.21 to
    # 15.4.23), unless a or b is a non-positive integer (a polynomial).
    polynomial = _nonpositive_integer(a) or _nonpositive_integer(b)
    infinite = z == 1 and Fraction(c) - Fraction(a) - Fraction(b) <= 0
    return [POLE] if infinite and not polynomial else []


def _mp_hyp2f1(a, b, c, z) -> mpmath.mpf:
    # mpmath's hyp2f1 (real for z <= 1); tested against the series and
    # connection formulas above, Euler's integral and closed forms.
    return mpmath.re(mpmath.hyp2f1(a, b, c, z))


HYP2F1 = Spec(
    name="hyp2f1",
    description="Gauss hypergeometric function 2F1(a, b; c; z) for real parameters and z <= 1",
    inputs=("a", "b", "c", "z"),
    tolerance=1e-13,
    tolerance_reason=(
        "The parameters and z are exact doubles. For every point the generator computes the "
        "rounding error of the standard evaluations (the Maclaurin series, Euler's and "
        "Pfaff's transformations, the connection formulas in 1 - z with their logarithmic "
        "case; DLMF 15.2.1, 15.8.1, 15.8.4, 15.8.10): 3k + 1 roundings for term k of a "
        "series, 40 units for the gamma functions and powers, and the condition number in z. "
        "The best of them loses at most 400 2^-53 = 4.4e-14 on the grid (tested), and "
        "1e-13 leaves a factor of 2. Points beyond that (next to zeros of the function) are "
        "left out by this rule"
    ),
    grid_description=(
        "every pair {a, b} from {-3, -0.5, 0.25, 0.5, 1, 1.7, 3, 8}, in alternating order, x c "
        "in {-1.5, 0.5, 1, 1.0000001, 2, 3.5, 6.7, 15} x z in {-1e6, -100, -10, -2.5, -1, "
        "-0.9, -0.5, -0.1, -1e-10, 0, 1e-10, 0.1, 0.3, 0.5, 0.7, 0.85, 0.9, 0.95, 0.99, 0.999, "
        "1 - 1e-6, 1}. Left out: points where every standard evaluation can lose more than "
        "400 2^-53 (computed). z = 1 with c - a - b <= 0 is tagged pole (infinite) unless a "
        "or b is a non-positive integer"
    ),
    grid=_hyp2f1_grid,
    mpmath_fn=_mp_hyp2f1,
    scipy_name="scipy.special.hyp2f1",
    scipy_fn=sc.hyp2f1,
    input_tags=_hyp2f1_tags,
)


# --- sph_harm_y (spherical harmonics) --------------------------------------------------

_SPH_THETA = (
    0.0, 1e-8, 0.001, 0.1, 0.7, 1.2, 1.5707963267948966, 2.0, 3.0, 3.14, 3.141592653589793,
)  # fmt: skip
_SPH_PHI = (0.0, 1.0, -2.5, 6.0)


def _sph_harm_grid() -> list[tuple[float, float, float, float]]:
    # Degrees 0 to 100 with the orders 0, +-1, +-2, +-n/2, +-(n - 1) and +-n,
    # and degree 300 with |m| <= 2; theta over [0, pi] with both poles (the
    # double nearest pi is not pi) and the equator.
    grid = []
    for n in (0, 1, 2, 3, 4, 5, 10, 20, 50, 100, 300):
        orders = {0, 1, 2} if n == 300 else {0, 1, 2, n // 2, n - 1, n}
        signed = {s * m for m in orders if 0 <= m <= n for s in (1, -1)}
        for m in sorted(signed):
            for theta in _SPH_THETA:
                for phi in _SPH_PHI if m else (1.0,):
                    grid.append((float(n), float(m), theta, phi))
    return grid


def _mp_sph_legendre(n: int, m: int, theta: mpmath.mpf, drop: int = 0) -> mpmath.mpf:
    # The normalized associated Legendre function sqrt((2n + 1) / (4 pi)
    # (n - m)! / (n + m)!) P_n^m(cos theta), m >= 0, with the Condon-Shortley
    # sign, divided by sin(theta)^drop: from order m upwards in the degree
    # (DLMF 14.10.3, normalized), which is stable.
    if m > n:
        return mpmath.mpf(0)
    x, s = mpmath.cos(theta), mpmath.sin(theta)
    p = mpmath.sqrt((2 * m + 1) / (4 * mpmath.pi)) * (-1) ** m * s ** (m - drop)
    for k in range(1, m + 1):
        p *= mpmath.sqrt(mpmath.mpf(2 * k - 1) / (2 * k))
    before = mpmath.mpf(0)
    for d in range(m + 1, n + 1):
        up = mpmath.sqrt(mpmath.mpf(4 * d * d - 1) / (d * d - m * m))
        down = mpmath.sqrt(mpmath.mpf((d - 1) ** 2 - m * m) / (4 * (d - 1) ** 2 - 1))
        p, before = up * (x * p - down * before), p
    return p


def _mp_sph_harm_y(n, m, theta, phi) -> list[mpmath.mpc]:
    # Y_n^m = P e^(i m phi) and Y_n^(-m) = (-1)^m conj(Y_n^m) (DLMF 14.30.1,
    # 14.30.6), with 20 guard digits. Tested against mpmath.spherharm and
    # closed forms.
    n, m = int(n), int(m)
    with mpmath.extradps(20):
        p = _mp_sph_legendre(n, abs(m), theta) * ((-1) ** m if m < 0 else 1)
        return [p * mpmath.cos(m * phi) + 1j * p * mpmath.sin(m * phi)]


def _sph_harm_scales(n: float, m: float, theta: float, phi: float) -> dict[str, list[float]]:
    # |cos(theta) sin(theta)^|m| Q'(cos theta)|, where the Legendre function
    # is sin(theta)^|m| Q(cos theta): what one rounding of cos(theta) moves
    # the result by. Q' brings in the function of order |m| + 1.
    n, m = int(n), abs(int(m))
    with mpmath.workdps(30):
        t = mpmath.mpf(theta)
        factor = mpmath.sqrt((n - m) * (n + m + 1))
        higher = _mp_sph_legendre(n, m + 1, t, drop=1)
        return {"y": [float(abs(mpmath.cos(t) * factor * higher))]}


def _sc_sph_harm_y(n: float, m: float, theta: float, phi: float) -> list[complex]:
    return [complex(sc.sph_harm_y(int(n), int(m), theta, phi))]


SPH_HARM_Y = Spec(
    name="sph_harm_y",
    description=(
        "Spherical harmonic Y_n^m(theta, phi) = sqrt((2n + 1) / (4 pi) (n - m)! / (n + m)!) "
        "P_n^m(cos theta) e^(i m phi), theta the polar and phi the azimuthal angle, with the "
        "Condon-Shortley sign (scipy.special.sph_harm_y). Output: one complex number, stored "
        "as real and imaginary part"
    ),
    inputs=("n", "m", "theta", "phi"),
    outputs=("y",),
    scale_formulas=(
        (
            "y",
            (
                "|cos(theta) sin(theta)^|m| Q'(cos theta)|, with the normalized Legendre "
                "function written as sin(theta)^|m| Q(cos theta): the change that a relative "
                "error of 1 in cos(theta) would cause to first order, so 2^-53 times it is "
                "what rounding cos(theta) costs, also next to a zero of Q (tested)"
            ),
        ),
    ),
    scale_fn=_sph_harm_scales,
    complex_outputs=("y",),
    tolerance=1e-13,
    tolerance_reason=(
        "Under rule C with the complex modulus (|v - r| <= T max(|r|, s)). The angles are exact "
        "doubles; a sound evaluation rounds cos(theta) (the scale), sin(theta)^|m| (|m| "
        "roundings), m phi (at most 600 on the grid, 6.7e-14 in the phase) and a stable "
        "recurrence in the degree. The plain double recurrence stays within 1e-13 max(|r|, s) "
        "on the grid (tested). 1e-13 as for the other functions"
    ),
    grid_description=(
        "n in {0, 1, 2, 3, 4, 5, 10, 20, 50, 100} with every m in {0, +-1, +-2, +-floor(n/2), "
        "+-(n - 1), +-n} (|m| <= n), and n = 300 with |m| <= 2, x theta in {0, 1e-8, 0.001, 0.1, "
        "0.7, 1.2, pi/2, 2, 3, 3.14, pi} (the doubles nearest pi/2 and pi) x phi in {0, 1, -2.5, "
        "6} (only phi = 1 for m = 0, where the result does not depend on it)"
    ),
    grid=_sph_harm_grid,
    mpmath_fn=_mp_sph_harm_y,
    scipy_name="scipy.special.sph_harm_y",
    scipy_fn=_sc_sph_harm_y,
)


# --- jnyn_zeros (zeros of Bessel functions) -----------------------------------------------

_BESSEL_ZERO_KINDS = ("j", "jp", "y", "yp")


def _jnyn_zeros_grid() -> list[tuple[float, float]]:
    # The first 20 zeros for whole orders up to 1000, the first 100 for
    # orders 0 and 1.
    orders = (0, 1, 2, 3, 5, 8, 10, 15, 20, 30, 50, 75, 100, 150, 200, 300, 500, 1000)
    return [(float(n), 20.0) for n in orders] + [(0.0, 100.0), (1.0, 100.0)]


def _bessel_zero_start(kind: str, n: int, k: int) -> mpmath.mpf:
    """The leading term of the zeros' uniform expansion for large order (DLMF
    10.21.41 to 10.21.43): n z(zeta) at zeta = n^(-2/3) times the k-th zero of
    Ai, Ai', Bi or Bi'."""
    zero = mpmath.airyaizero if kind[0] == "j" else mpmath.airybizero
    airy = zero(k, derivative=1 if kind.endswith("p") else 0)
    target = 2 * (-airy) ** 1.5 / (3 * mpmath.mpf(n))  # sqrt(z^2 - 1) - arcsec z
    z = 1 + target + (3 * target) ** (mpmath.mpf(2) / 3) / 2
    for _ in range(12):
        root = mpmath.sqrt(z * z - 1)
        z -= (root - mpmath.acos(1 / z) - target) * z / root
    return n * z


def _mp_bessel_pair(kind: str, n: int, x: mpmath.mpf) -> tuple[mpmath.mpf, mpmath.mpf]:
    """(f_(n-1)(x), f_n(x)) for f = J or Y and n >= 1. Y goes up from Y_0 and
    Y_1 by the recurrence DLMF 10.6.1, which is stable upwards for Y (much
    faster than mpmath's bessely at a large whole order)."""
    if kind[0] == "j":
        return mpmath.besselj(n - 1, x), mpmath.besselj(n, x)
    with mpmath.extradps(15):
        low, high = mpmath.bessely(0, x), mpmath.bessely(1, x)
        for k in range(1, n):
            low, high = high, 2 * k / x * high - low
    return low, high


def _bessel_zero(kind: str, n: int, k: int) -> mpmath.mpf:
    """The k-th positive zero of J_n, J_n', Y_n or Y_n'."""
    if n == 0:
        if kind in ("jp", "yp"):  # J_0' = -J_1 and Y_0' = -Y_1
            return _bessel_zero(kind[0], 1, k)
        return (mpmath.besseljzero if kind == "j" else mpmath.besselyzero)(0, k)
    target = mpmath.mp.dps + 5
    dps = 20
    with mpmath.workdps(dps):
        x = _bessel_zero_start(kind, n, k)
    # Newton's method, doubling the precision once the step is small
    # (quadratic convergence); f'' comes from Bessel's equation.
    while True:
        with mpmath.workdps(dps + 10):
            below, f = _mp_bessel_pair(kind, n, x)
            df = below - n * f / x
            step = f / df
            if kind.endswith("p"):
                step = df / (-df / x - (1 - (n / x) ** 2) * f)
            x = x - step
            small = abs(step) < abs(x) * mpmath.mpf(10) ** (-dps // 2 - 1)
        if small and dps >= target:
            return x
        if small:
            dps = min(2 * dps, target)


def _mp_jnyn_zeros(n: mpmath.mpf, nt: mpmath.mpf) -> tuple[list[mpmath.mpf], ...]:
    # Tested: a sign change of the function between the neighbouring
    # doubles, the interlacing of the four families and their spacing (no
    # zero skipped), and mpmath's own besseljzero and besselyzero.
    return tuple(
        [_bessel_zero(kind, int(n), k) for k in range(1, int(nt) + 1)]
        for kind in _BESSEL_ZERO_KINDS
    )


def _sc_jnyn_zeros(n: float, nt: float) -> tuple:
    return tuple(sc.jnyn_zeros(int(n), int(nt)))


JNYN_ZEROS = Spec(
    name="jnyn_zeros",
    description=(
        "The first nt positive zeros of the Bessel functions J_n (output j), J_n' (jp), Y_n (y) "
        "and Y_n' (yp) of whole order n >= 0; x = 0 is not counted as a zero of J_0'. "
        "scipy.special.jn_zeros gives the first of the four"
    ),
    inputs=("n", "nt"),
    outputs=_BESSEL_ZERO_KINDS,
    scale_formulas=tuple(
        (
            kind,
            (
                "0 for every element: each zero is judged by its relative error alone (it is a "
                "simple zero away from 0, where a double-precision Newton step is accurate to "
                "a few units of rounding)"
            ),
        )
        for kind in _BESSEL_ZERO_KINDS
    ),
    scale_fn=lambda n, nt: {kind: [0.0] * int(nt) for kind in _BESSEL_ZERO_KINDS},
    tolerance=1e-13,
    tolerance_reason=(
        "n is exact. A zero x found by Newton's method moves by |f error| / |f'(x)|; a sound "
        "evaluation of f errs by a few units of 2^-53 of the terms, and rounding x itself by "
        "|x f'(x)| 2^-53, so the relative error of x is a few units of 2^-53. 1e-13 as for the "
        "Bessel functions"
    ),
    grid_description=(
        "nt = 20 for n in {0, 1, 2, 3, 5, 8, 10, 15, 20, 30, 50, 75, 100, 150, 200, 300, 500, "
        "1000}, and nt = 100 for n = 0 and 1"
    ),
    grid=_jnyn_zeros_grid,
    mpmath_fn=_mp_jnyn_zeros,
    scipy_name="scipy.special.jnyn_zeros",
    scipy_fn=_sc_jnyn_zeros,
)


# --- gammainc --------------------------------------------------------------

_GAMMAINC_A = (0.1, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0, 200.0, 500.0, 1000.0)
_GAMMAINC_X = (
    0.0, 0.001, 0.01, 0.1, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0,
    100.0, 200.0, 500.0, 1000.0, 2000.0,
)  # fmt: skip


def _gammainc_grid() -> list[tuple[float, float]]:
    # Every a is also an x, so the grid includes x = a, where P is close to
    # 1/2 and the series / continued-fraction transition lies.
    return sorted(itertools.product(_GAMMAINC_A, _GAMMAINC_X))


def _mp_gammainc(a: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    return mpmath.gammainc(a, 0, x, regularized=True)


GAMMAINC = Spec(
    name="gammainc",
    description="Regularized lower incomplete gamma function P(a, x) = gamma(a, x) / Gamma(a)",
    inputs=("a", "x"),
    tolerance=5e-13,
    tolerance_reason=(
        "P is the prefix x^a e^-x / Gamma(a + 1) times a well-conditioned series or continued "
        "fraction. On this grid the logarithms of the prefix's factors reach 1.6e4 in "
        "magnitude while their sum stays above -745; forming them separately in double "
        "precision loses up to 1.6e4 * 2^-53 (about 2e-12), and combining them before "
        "rounding (Temme; Boost) loses far less. 5e-13 demands the careful approach and is "
        "1.4x the worst SciPy error on this grid (3.5e-13 at a = 1000, x = 500); the patched "
        "puruspe in fixes/puruspe stays within 1.7e-13 on the gamma grids and 3.4e-13 on 6,300 "
        "random inputs. Tightened from 1e-12 by the owner on 2026-12-11 "
        "(docs/tolerance-proposal.md)"
    ),
    grid_description=(
        "a in {0.1, 0.5, 1, 2, 5, 10, 20, 50, 100, 200, 500, 1000} x "
        "x in {0, 0.001, 0.01, 0.1, 0.5, 1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000}"
    ),
    grid=_gammainc_grid,
    mpmath_fn=_mp_gammainc,
    scipy_name="scipy.special.gammainc",
    scipy_fn=sc.gammainc,
)


# --- betainc ---------------------------------------------------------------

_BETAINC_AB = (0.1, 0.5, 1.0, 2.0, 5.0, 10.0, 100.0, 1000.0, 10000.0)
_BETAINC_X = (0.01, 0.1, 0.3, 0.5, 0.7, 0.9, 0.99)


def _betainc_grid() -> list[tuple[float, float, float]]:
    # Every (a, b, x) triple, plus x = a/(a+b) (the mode region, where the
    # result is far from 0 and 1 even for large a and b).
    triples = set(itertools.product(_BETAINC_AB, _BETAINC_AB, _BETAINC_X))
    triples |= {(a, b, a / (a + b)) for a in _BETAINC_AB for b in _BETAINC_AB}
    return sorted(triples)


def _mp_betainc(a: mpmath.mpf, b: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    """I_x(a, b) for 0 < x < 1 by the hypergeometric series DLMF 8.17.8:

        I_x(a, b) = x^a (1-x)^b / (a B(a, b)) * sum_n (a+b)_n / (a+1)_n x^n,

    used for x <= (a+1)/(a+b+2), where the term ratio (a+b+n) x / (a+1+n) is
    below 1 from the start, and the symmetry I_x(a, b) = 1 - I_(1-x)(b, a)
    otherwise. All terms are positive, so the sum has no cancellation.

    mpmath.betainc is not used because it takes minutes per point near the
    mode for a, b around 1e4. Tested against mpmath.betainc and an exact
    binomial sum in tests/test_functions.py.
    """
    y = mpmath.fsub(1, x, exact=True)
    if x > (a + 1) / (a + b + 2):
        return 1 - _mp_betainc(b, a, y)
    eps = mpmath.mpf(2) ** (-mpmath.mp.prec - 10)
    total = term = mpmath.mpf(1)
    n = 0
    while True:
        ratio = (a + b + n) * x / (a + 1 + n)
        term *= ratio
        total += term
        n += 1
        # The ratio decreases with n when b >= 1 and stays below x when
        # b < 1, which bounds the remaining tail geometrically.
        bound = ratio if b >= 1 else x
        if term * bound / (1 - bound) < eps * total:
            break
    return x**a * y**b / (a * mpmath.beta(a, b)) * total


BETAINC = Spec(
    name="betainc",
    description="Regularized incomplete beta function I_x(a, b) = B(x; a, b) / B(a, b)",
    inputs=("a", "b", "x"),
    tolerance=5e-13,
    tolerance_reason=(
        "I is the prefix x^a (1-x)^b / (a B(a, b)) times a well-conditioned series or "
        "continued fraction. On this grid the logarithms of the prefix's factors reach "
        "2.8e4 in magnitude (a = b = 1e4) while their sum stays above -745; forming them "
        "separately in double precision loses up to 2.8e4 * 2^-53 (about 3e-12), and "
        "combining them before rounding (Boost's Lanczos-based prefix) loses far less. "
        "5e-13 demands the careful approach and is 4.5x the worst SciPy error on this grid "
        "(1.1e-13); the patched puruspe in fixes/puruspe stays within 1.1e-13 here and 3.0e-13 "
        "on 20,000 random inputs. Tightened from 1e-12 by the owner on 2026-12-11 "
        "(docs/tolerance-proposal.md)"
    ),
    grid_description=(
        "a, b in {0.1, 0.5, 1, 2, 5, 10, 100, 1000, 10000} x "
        "x in {0.01, 0.1, 0.3, 0.5, 0.7, 0.9, 0.99}, plus x = a/(a+b)"
    ),
    grid=_betainc_grid,
    mpmath_fn=_mp_betainc,
    scipy_name="scipy.special.betainc",
    scipy_fn=sc.betainc,
)


# --- betainc_large -----------------------------------------------------------

_BETAINC_LARGE_AB = (3001.0, 5000.0, 20000.0, 100000.0)
_BETAINC_LARGE_K = (-30, -20, -10, -5, -2, -1, 0, 1, 2, 5, 10, 20, 30)


def _betainc_large_grid() -> list[tuple[float, float, float]]:
    # Both parameters above 3000, where puruspe switches to Gauss-Legendre
    # quadrature. x = mean + k standard deviations of the beta distribution,
    # so every row covers both tails (I near 0 and near 1) and the centre.
    # k = +-20 and +-30 (results down to 7e-316, below the normal range) are
    # where the quadrature's fixed nodes no longer resolve the integrand
    # (finding 001).
    points = set()
    for a, b in itertools.product(_BETAINC_LARGE_AB, repeat=2):
        mean = a / (a + b)
        sd = math.sqrt(a * b / ((a + b) ** 2 * (a + b + 1)))
        points |= {(a, b, mean + k * sd) for k in _BETAINC_LARGE_K}
    return sorted(points)


BETAINC_LARGE = Spec(
    name="betainc_large",
    description=(
        "Regularized incomplete beta function I_x(a, b) for large a and b "
        "(same function as betainc)"
    ),
    inputs=("a", "b", "x"),
    tolerance=1e-12,
    tolerance_reason=(
        "Same reasoning as betainc: the logarithms of the prefix's factors reach "
        "2.8e5 in magnitude here (a = b = 1e5), so forming them separately in double "
        "precision loses up to 2.8e5 * 2^-53 (about 3e-11), while combining them before "
        "rounding does not. 1e-12 is 1.1x the worst SciPy error on this grid (9.1e-13, "
        "30 standard deviations from the mean; 1.5e-13 within 10), so it stays when betainc "
        "is tightened to 5e-13 (owner, 2026-12-11)"
    ),
    grid_description=(
        "a, b in {3001, 5000, 2e4, 1e5} x x = a/(a+b) + k sd, "
        "k in {-30, -20, -10, -5, -2, -1, 0, 1, 2, 5, 10, 20, 30}, "
        "sd the standard deviation of Beta(a, b)"
    ),
    grid=_betainc_large_grid,
    mpmath_fn=_mp_betainc,
    scipy_name="scipy.special.betainc",
    scipy_fn=sc.betainc,
)


# --- betainc_switch ----------------------------------------------------------

_BETAINC_SWITCH_A = (1.0, 10.0, 100.0, 1000.0, 10000.0, 100000.0)
_BETAINC_SWITCH_B = (0.01, 0.02, 0.05, 0.2, 0.5)
_BETAINC_SWITCH_Y = (1e-1, 1e-2, 1e-4, 1e-6, 1e-8, 1e-10)
_BETAINC_SWITCH_AB = (10.0, 100.0, 1000.0, 2900.0)
# Worst points of the 2026-10-14 random spot-check (finding 001), as quoted there.
_BETAINC_SWITCH_SPOT = (
    (73256.2, 0.01866, 0.9999945374),
    (58386.6, 0.01965, 0.9999866779),
    (97698.9, 0.0166, 0.9999973151),
    (7457.77, 0.02365, 0.9998657733),
    (15.766, 0.01229, 0.9565398173),
)


def _betainc_switch_grid() -> list[tuple[float, float, float]]:
    # Where the choice between the direct form I_x(a, b) and the complement
    # 1 - I_(1-x)(b, a) decides the accuracy (finding 001):
    # - small b with x close to 1, where I is still far from 1: x = 1 - y;
    # - b > 2, halfway between puruspe 0.4.4's switch (a+1)/(a+2b) and
    #   Numerical Recipes' (a+1)/(a+b+2).
    # Left out: y < 1e-2 with a * y >= 2 (only a = 1e5, y = 1e-4), where x is
    # below every candidate switch point, so all use the direct fraction,
    # and the reference series needs about 1/y terms (minutes per point).
    small_b = {
        (a, b, 1 - y)
        for a, b, y in itertools.product(_BETAINC_SWITCH_A, _BETAINC_SWITCH_B, _BETAINC_SWITCH_Y)
        if y >= 1e-2 or a * y < 2
    }
    between = {
        (a, b, ((a + 1) / (a + 2 * b) + (a + 1) / (a + b + 2)) / 2)
        for a, b in itertools.product(_BETAINC_SWITCH_AB, repeat=2)
    }
    # Points already in betainc are left out.
    return sorted((small_b | between | set(_BETAINC_SWITCH_SPOT)) - set(_betainc_grid()))


BETAINC_SWITCH = Spec(
    name="betainc_switch",
    description=(
        "Regularized incomplete beta function I_x(a, b) where the choice between "
        "I_x(a, b) and 1 - I_(1-x)(b, a) matters (same function as betainc)"
    ),
    inputs=("a", "b", "x"),
    tolerance=5e-13,
    tolerance_reason=(
        "Same reasoning as betainc: the logarithms of the prefix's factors reach 1.1e6 in "
        "magnitude here (ln Gamma(1e5)), so forming them separately in double precision loses "
        "up to about 1e-10, and computing a small I as 1 - I_(1-x)(b, a) magnifies that by "
        "(1 - I)/I. Combining them before rounding, and computing the smaller of I and 1 - I "
        "directly, avoids both. 5e-13 is 8.5x the worst SciPy error on this grid (5.9e-14); "
        "the patched puruspe in fixes/puruspe stays within 1.7e-14. Tightened from 1e-12 by "
        "the owner on 2026-12-11 (docs/tolerance-proposal.md)"
    ),
    grid_description=(
        "a in {1, 10, 100, 1e3, 1e4, 1e5} x b in {0.01, 0.02, 0.05, 0.2, 0.5} x "
        "x = 1 - y, y in {1e-1, 1e-2, 1e-4, 1e-6, 1e-8, 1e-10}; a, b in {10, 100, 1000, "
        "2900} with x halfway between (a+1)/(a+2b) and (a+1)/(a+b+2); 5 points from a "
        "random spot-check (finding 001); without a = 1e5 with y = 1e-4 and points in betainc"
    ),
    grid=_betainc_switch_grid,
    mpmath_fn=_mp_betainc,
    scipy_name="scipy.special.betainc",
    scipy_fn=sc.betainc,
)


# --- kv --------------------------------------------------------------------

_KV_NU = (0.0, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0)
_KV_X = (
    0.01, 0.0631, 0.1, 0.25, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0, 200.0, 500.0, 700.0,
)  # fmt: skip


def _kv_grid() -> list[tuple[float, float]]:
    # Integer orders, so the same data checks integer-order implementations.
    # x = 0.0631 is the pilot point where SciPy returns inf for nu = 100.
    return sorted(itertools.product(_KV_NU, _KV_X))


KV = Spec(
    name="kv",
    description="Modified Bessel function of the second kind K_nu(x), integer order",
    inputs=("nu", "x"),
    tolerance=1e-13,
    tolerance_reason=(
        "For small x, K_nu(x) is about Gamma(nu)/2 * (2/x)^nu; rounding the base to a double "
        "is amplified by the exponent, up to 100 * 2^-53 (about 1e-14) at nu = 100; for large "
        "x it is about sqrt(pi/(2x)) e^-x with x exact. 1e-13 allows that plus a few ulps of "
        "further arithmetic"
    ),
    grid_description=(
        "nu in {0, 1, 2, 5, 10, 20, 50, 100} x x in {0.01, 0.0631, 0.1, 0.25, 0.5, 1, 2, 5, "
        "10, 20, 50, 100, 200, 500, 700}; K_100(0.01) overflows"
    ),
    grid=_kv_grid,
    mpmath_fn=mpmath.besselk,
    scipy_name="scipy.special.kv",
    scipy_fn=sc.kv,
)


# --- yv --------------------------------------------------------------------

# Integer orders, so the same data checks integer-order implementations.
_YV_NU = (0.0, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0, 200.0, 500.0)
_YV_X = (1e-10, 1e-5, 1e-3, 0.01, 0.1, 0.25, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0)
_YV_LARGE_X = (50.0, 100.0, 200.0, 500.0, 1e3, 1e4, 1e5, 1e6)


def _yv_grid() -> list[tuple[float, float]]:
    return sorted(itertools.product(_YV_NU, _YV_X))


def _yv_large_grid() -> list[tuple[float, float]]:
    return sorted(itertools.product(_YV_NU, _YV_LARGE_X))


def yv_condition(nu: float, x: float) -> mpmath.mpf:
    """|x Y_nu'(x) / Y_nu(x)|: the relative change of Y per relative change of x.

    An error of e (relative) in any quantity proportional to x, such as the
    phase x - (2 nu + 1) pi / 4 of the large-x expansion rounded to a double,
    changes Y by about this times e.
    """
    return abs(x * mpmath.bessely(nu, x, derivative=1) / mpmath.bessely(nu, x))


YV = Spec(
    name="yv",
    description="Bessel function of the second kind Y_nu(x), integer order, x <= 20",
    inputs=("nu", "x"),
    tolerance=1e-13,
    tolerance_reason=(
        "Rounding a quantity proportional to x to a double changes Y by the condition number "
        "|x Y'/Y| times 2^-53. On this grid the condition number is at most 430 (about nu for "
        "small x; 426 at nu = 2, x = 10, near a zero), so up to 4.8e-14 is unavoidable; 1e-13 allows that plus a few ulps of further arithmetic, as for kv"
    ),
    grid_description=(
        "nu in {0, 1, 2, 5, 10, 20, 50, 100, 200, 500} x x in {1e-10, 1e-5, 1e-3, 0.01, 0.1, "
        "0.25, 0.5, 1, 2, 5, 10, 20}; Y overflows to -inf for large nu at small x"
    ),
    grid=_yv_grid,
    mpmath_fn=mpmath.bessely,
    scipy_name="scipy.special.yv",
    scipy_fn=sc.yv,
)

YV_LARGE = Spec(
    name="yv_large",
    description="Bessel function of the second kind Y_nu(x), integer order, x from 50 to 1e6",
    inputs=("nu", "x"),
    tolerance=5e-10,
    tolerance_reason=(
        "For large x, Y oscillates with phase about x - (2 nu + 1) pi / 4, which cannot be "
        "held exactly in a double: rounding it costs the condition number |x Y'/Y| times "
        "2^-53. The condition number grows like x and reaches 2.2e6 on this grid (nu = 1, "
        "x = 1e6), so up to 2.4e-10 is unavoidable for a method that rounds the phase; 5e-10 "
        "allows 2x that and is 19x the worst SciPy error on this grid (2.6e-11 at nu = 500, "
        "x = 1e6). It is loose for the smaller x here: the report shows each error"
    ),
    grid_description=(
        "nu in {0, 1, 2, 5, 10, 20, 50, 100, 200, 500} x x in {50, 100, 200, 500, 1e3, 1e4, "
        "1e5, 1e6}"
    ),
    grid=_yv_large_grid,
    mpmath_fn=mpmath.bessely,
    scipy_name="scipy.special.yv",
    scipy_fn=sc.yv,
)


# --- jv --------------------------------------------------------------------

# The same grids as yv (integer orders), so J and Y are checked at the same points.


def jv_condition(nu: float, x: float) -> mpmath.mpf:
    """|x J_nu'(x) / J_nu(x)|: the relative change of J per relative change of x."""
    return abs(x * mpmath.besselj(nu, x, derivative=1) / mpmath.besselj(nu, x))


JV = Spec(
    name="jv",
    description="Bessel function of the first kind J_nu(x), integer order, x <= 20",
    inputs=("nu", "x"),
    tolerance=1e-13,
    tolerance_reason=(
        "Rounding a quantity proportional to x to a double changes J by the condition number "
        "|x J'/J| times 2^-53. On this grid the condition number is at most 200 (about nu for "
        "small x), so up to 2.2e-14 is unavoidable; 1e-13 allows that plus a few ulps of "
        "further arithmetic, as for yv. Results below 2.2e-308 are judged relative to that "
        "number (conventions), so the underflowed J_500(1e-10) etc. need no special rule"
    ),
    grid_description=(
        "nu in {0, 1, 2, 5, 10, 20, 50, 100, 200, 500} x x in {1e-10, 1e-5, 1e-3, 0.01, 0.1, "
        "0.25, 0.5, 1, 2, 5, 10, 20} (the yv grid); J underflows to 0 for large nu at small x"
    ),
    grid=_yv_grid,
    mpmath_fn=mpmath.besselj,
    scipy_name="scipy.special.jv",
    scipy_fn=sc.jv,
)

JV_LARGE = Spec(
    name="jv_large",
    description="Bessel function of the first kind J_nu(x), integer order, x from 50 to 1e6",
    inputs=("nu", "x"),
    tolerance=5e-10,
    tolerance_reason=(
        "For large x, J oscillates with phase about x - (2 nu + 1) pi / 4, which cannot be "
        "held exactly in a double: rounding it costs the condition number |x J'/J| times "
        "2^-53. The condition number grows like x and reaches 2.2e6 on this grid (nu = 0, "
        "x = 1e6), so up to 2.4e-10 is unavoidable for a method that rounds the phase; 5e-10 "
        "allows 2x that, the same as yv_large; SciPy's worst on this grid is 2.0e-10 (nu = "
        "200, x = 1e4). It is loose for the smaller x here: the report shows each error"
    ),
    grid_description=(
        "nu in {0, 1, 2, 5, 10, 20, 50, 100, 200, 500} x x in {50, 100, 200, 500, 1e3, 1e4, "
        "1e5, 1e6} (the yv_large grid)"
    ),
    grid=_yv_large_grid,
    mpmath_fn=mpmath.besselj,
    scipy_name="scipy.special.jv",
    scipy_fn=sc.jv,
)

# --- iv --------------------------------------------------------------------

# Integer orders on the yv grids (so In can use the data), but larger x stops
# before the overflow edge (I_0(x) overflows near x = 713.99) and a little past it.
_IV_LARGE_X = (50.0, 100.0, 200.0, 500.0, 700.0, 710.0, 720.0, 1000.0)
# Non-integer orders, for implementations of real order only.
_IV_NONINT_NU = (0.25, 0.5, 1.5, 2.7, 10.5, 25.25, 100.5, 200.75)
_IV_NONINT_X = (1e-5, 0.01, 0.1, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0, 500.0, 700.0)


def _iv_large_grid() -> list[tuple[float, float]]:
    return sorted(itertools.product(_YV_NU, _IV_LARGE_X))


def _iv_nonint_grid() -> list[tuple[float, float]]:
    return sorted(itertools.product(_IV_NONINT_NU, _IV_NONINT_X))


def iv_condition(nu: float, x: float) -> mpmath.mpf:
    """|x I_nu'(x) / I_nu(x)|: the relative change of I per relative change of x.

    About nu for small x and about x for large x (I grows like e^x).
    """
    return abs(x * mpmath.besseli(nu, x, derivative=1) / mpmath.besseli(nu, x))


IV = Spec(
    name="iv",
    description="Modified Bessel function of the first kind I_nu(x), integer order, x <= 20",
    inputs=("nu", "x"),
    tolerance=1e-13,
    tolerance_reason=(
        "Rounding a quantity proportional to x to a double changes I by the condition number "
        "|x I'/I| times 2^-53. On this grid the condition number is at most 201 (about nu for "
        "small x), so up to 2.2e-14 is unavoidable; 1e-13 allows that plus a few ulps of "
        "further arithmetic, as for jv; SciPy's worst on this grid is 6.2e-14 (nu = 100, "
        "x = 0.1). Results below 2.2e-308 are judged relative to that number (conventions), "
        "so the underflowed I_500(1e-10) etc. need no special rule"
    ),
    grid_description=(
        "nu in {0, 1, 2, 5, 10, 20, 50, 100, 200, 500} x x in {1e-10, 1e-5, 1e-3, 0.01, 0.1, "
        "0.25, 0.5, 1, 2, 5, 10, 20} (the yv grid); I underflows to 0 for large nu at small x"
    ),
    grid=_yv_grid,
    mpmath_fn=mpmath.besseli,
    scipy_name="scipy.special.iv",
    scipy_fn=sc.iv,
)

IV_LARGE = Spec(
    name="iv_large",
    description="Modified Bessel function of the first kind I_nu(x), integer order, x from 50 to 1000",
    inputs=("nu", "x"),
    tolerance=2e-13,
    tolerance_reason=(
        "For large x, I grows like e^(nu eta) with nu eta about x (uniform expansion, DLMF "
        "10.41.3); rounding that exponent to a double costs the condition number |x I'/I| "
        "times 2^-53. On this grid the condition number is at most 876 at a finite point "
        "(nu = 500, x = 720), so up to 9.7e-14 is unavoidable for a method that rounds the "
        "exponent; 2e-13 allows 2x that. SciPy's worst finite result here is 1.7e-13 (nu = "
        "500, x = 710); it returns inf for I_100(720) = 7.1e307"
    ),
    grid_description=(
        "nu in {0, 1, 2, 5, 10, 20, 50, 100, 200, 500} x x in {50, 100, 200, 500, 700, 710, "
        "720, 1000}; I overflows from x = 720 for nu <= 50 and at x = 1000 for every nu"
    ),
    grid=_iv_large_grid,
    mpmath_fn=mpmath.besseli,
    scipy_name="scipy.special.iv",
    scipy_fn=sc.iv,
)

IV_NONINT = Spec(
    name="iv_nonint",
    description="Modified Bessel function of the first kind I_nu(x), non-integer order",
    inputs=("nu", "x"),
    tolerance=2e-13,
    tolerance_reason=(
        "Same reasoning as iv and iv_large: the condition number |x I'/I| is at most 728 on "
        "this grid (nu = 200.75, x = 700), so up to 8.1e-14 is unavoidable; 2e-13 allows 2x "
        "that, the same as iv_large. SciPy's worst on this grid is 8.0e-14 (nu = 100.5, "
        "x = 0.1)"
    ),
    grid_description=(
        "nu in {0.25, 0.5, 1.5, 2.7, 10.5, 25.25, 100.5, 200.75} x x in {1e-5, 0.01, 0.1, 1, "
        "2, 5, 10, 20, 50, 100, 500, 700}; I underflows to 0 for large nu at small x"
    ),
    grid=_iv_nonint_grid,
    mpmath_fn=mpmath.besseli,
    scipy_name="scipy.special.iv",
    scipy_fn=sc.iv,
)

# --- j0, j1 (Bessel J of order 0 and 1) -----------------------------------------

# The single-order functions SciPy has besides jv (libm's j0 and j1 match them).
# Up to |x| = 20 every quarter (exact in binary), small and tiny |x| where J_0 is 1
# and J_1 is x/2 to double precision, and the subnormal and smallest normal doubles;
# larger |x|, where the usual methods switch to the Hankel expansion, in their own
# datasets with the looser tolerance that the rounded phase needs (as jv_large).
# J_0 is even and J_1 odd, so every point comes with its negative.
_J01_LARGE_X = (
    25.0, 30.0, 40.0, 50.0, 75.0, 100.0, 150.0, 200.0, 300.0, 500.0, 750.0, 1e3, 2e3, 5e3,
    1e4, 2e4, 5e4, 1e5, 2e5, 5e5, 1e6,
)  # fmt: skip


def _j01_grid() -> list[tuple[float]]:
    dense = [i / 4 for i in range(81)]
    small = [float(f"1e-{k}") for k in range(1, 21)]
    tiny = [float(f"1e-{k}") for k in range(30, 301, 10)] + [5e-324, 1e-310, 2.0**-1022]
    positive = dense + small + tiny
    return [(x,) for x in sorted(set(positive + [-x for x in positive]))]


def _j01_large_grid() -> list[tuple[float]]:
    return [(x,) for x in sorted(_J01_LARGE_X + tuple(-x for x in _J01_LARGE_X))]


def _mp_j0(x: mpmath.mpf) -> mpmath.mpf:
    return mpmath.besselj(0, x)


def _mp_j1(x: mpmath.mpf) -> mpmath.mpf:
    return mpmath.besselj(1, x)


_J01_GRID_DESCRIPTION = (
    "x = 0..20 step 0.25, 10^-k for k = 1..20 and 30..300 step 10, 5e-324, 1e-310 and "
    "2^-1022, each with its negative"
)
_J01_LARGE_GRID_DESCRIPTION = (
    "|x| in {25, 30, 40, 50, 75, 100, 150, 200, 300, 500, 750, 1e3, 2e3, 5e3, 1e4, 2e4, 5e4, "
    "1e5, 2e5, 5e5, 1e6}, both signs"
)

J0 = Spec(
    name="j0",
    description="Bessel function of the first kind of order 0, J_0(x), |x| <= 20",
    inputs=("x",),
    tolerance=1e-13,
    tolerance_reason=(
        "As for jv: rounding a quantity proportional to x to a double changes J_0 by the "
        "condition number |x J_0'/J_0| = |x J_1/J_0| times 2^-53. The grid keeps clear of the "
        "zeros of J_0 (where the condition number has no bound); on it the condition number "
        "is at most 284 (x = 11.75, next to the zero at 11.79), so up to 3.2e-14 is "
        "unavoidable; 1e-13 allows that plus a few ulps of further arithmetic"
    ),
    grid_description=_J01_GRID_DESCRIPTION,
    grid=_j01_grid,
    mpmath_fn=_mp_j0,
    scipy_name="scipy.special.j0",
    scipy_fn=sc.j0,
)

J1 = Spec(
    name="j1",
    description="Bessel function of the first kind of order 1, J_1(x), |x| <= 20",
    inputs=("x",),
    tolerance=2e-13,
    tolerance_reason=(
        "As for j0, with the condition number |x J_1'/J_1| = |x J_0/J_1 - 1|. The grid keeps "
        "clear of the zeros of J_1; on it the condition number is at most 562 (x = 16.5, "
        "next to the zero at 16.47), so up to 6.2e-14 is unavoidable; 2e-13 allows 2x that, "
        "as iv_nonint. J_1(x) is about x/2 for tiny x, so it is subnormal below about "
        "|x| = 4.5e-308 (judged relative to 2.2e-308, conventions)"
    ),
    grid_description=_J01_GRID_DESCRIPTION,
    grid=_j01_grid,
    mpmath_fn=_mp_j1,
    scipy_name="scipy.special.j1",
    scipy_fn=sc.j1,
)

J0_LARGE = Spec(
    name="j0_large",
    description="Bessel function of the first kind of order 0, J_0(x), |x| from 25 to 1e6",
    inputs=("x",),
    tolerance=5e-10,
    tolerance_reason=(
        "As for jv_large: J_0 oscillates with phase about x - pi/4, which cannot be held "
        "exactly in a double, so a method that rounds it loses the condition number "
        "|x J_1/J_0| times 2^-53. The grid keeps clear of the zeros of J_0; on it the "
        "condition number is at most 2.2e6 (x = 1e6), so up to 2.4e-10 is unavoidable; "
        "5e-10 allows 2x that, the same as jv_large. It is loose for the smaller |x| here: "
        "the report shows each error"
    ),
    grid_description=_J01_LARGE_GRID_DESCRIPTION,
    grid=_j01_large_grid,
    mpmath_fn=_mp_j0,
    scipy_name="scipy.special.j0",
    scipy_fn=sc.j0,
)

J1_LARGE = Spec(
    name="j1_large",
    description="Bessel function of the first kind of order 1, J_1(x), |x| from 25 to 1e6",
    inputs=("x",),
    tolerance=2e-10,
    tolerance_reason=(
        "As for j0_large, with the phase about x - 3 pi/4 and the condition number "
        "|x J_0/J_1 - 1|, at most 4.6e5 on this grid (x = 1e6), so up to 5.1e-11 is "
        "unavoidable; 2e-10 allows 2x that, rounded up. It is loose for the smaller |x| "
        "here: the report shows each error"
    ),
    grid_description=_J01_LARGE_GRID_DESCRIPTION,
    grid=_j01_large_grid,
    mpmath_fn=_mp_j1,
    scipy_name="scipy.special.j1",
    scipy_fn=sc.j1,
)


# --- k0 (modified Bessel K of order 0) -----------------------------------------


def _k0_grid() -> list[tuple[float]]:
    # Every quarter up to 25 (exact in binary), decades down to the subnormal
    # doubles where K_0(x) grows like -ln(x), and large x up to and past the
    # underflow (K_0(x) is about sqrt(pi/(2x)) e^-x: subnormal from about x = 705.3
    # and rounded to 0 from about 742.05). x = 0 (K_0 = +inf) and negative x (complex) are
    # poles by the rule below.
    dense = [i / 4 for i in range(101)]
    decades = [float(f"1e-{k}") for k in range(1, 11)] + [
        float(f"1e-{k}") for k in range(20, 301, 10)
    ]
    # 1.5e-323 is an odd multiple of the smallest subnormal, where halving x rounds
    # (finding 147).
    tiny = [5e-324, 1.5e-323, 1e-310, 2.0**-1022]
    large = [30.0, 40.0, 50.0, 75.0, 100.0, 150.0, 200.0, 300.0, 500.0, 600.0, 700.0]
    edge = [705.0, 706.0, 710.0, 720.0, 730.0, 740.0, 742.0, 742.5, 745.0, 750.0, 1e3, 1e10, 1e300]
    negative = [-1e-300, -0.5, -1.0, -10.0]
    return [(x,) for x in sorted(set(dense + decades + tiny + large + edge + negative))]


def _k0_tags(x: float) -> list[str]:
    # K_0 has a logarithmic pole at 0 and is complex for x < 0.
    return [POLE] if x <= 0 else []


def _mp_k0(x: mpmath.mpf) -> mpmath.mpf:
    return mpmath.besselk(0, x)


K0 = Spec(
    name="k0",
    description="Modified Bessel function of the second kind of order 0, K_0(x)",
    inputs=("x",),
    tolerance=1e-13,
    tolerance_reason=(
        "As for kv: for small x, K_0(x) is about -ln(x/2) - gamma with x exact, and for large "
        "x about sqrt(pi/(2x)) e^-x with x exact, so a careful method loses only a few ulps "
        "of arithmetic (the condition number |x K_1/K_0| reaches about 705 where the result "
        "is still normal, but it only matters for an inexact x). Results below 2.2e-308 are "
        "judged relative to that number (conventions). 1e-13 as for the other functions"
    ),
    grid_description=(
        "x = 0..25 step 0.25; 10^-k for k = 1..10 and 20..300 step 10; 5e-324, 1.5e-323 "
        "(finding 147), 1e-310, 2^-1022; x in {30, 40, 50, 75, 100, 150, 200, 300, 500, 600, 700, 705, 706, 710, 720, "
        "730, 740, 742, 742.5, 745, 750, 1e3, 1e10, 1e300}; x in {-1e-300, -0.5, -1, -10} and "
        "x = 0 are poles (K_0 is +inf at 0 and complex for x < 0); K_0 is subnormal from about "
        "x = 705.3 and rounds to 0 from about 742.05"
    ),
    grid=_k0_grid,
    mpmath_fn=_mp_k0,
    scipy_name="scipy.special.k0",
    scipy_fn=sc.k0,
    input_tags=_k0_tags,
)


# --- fresnel_s, fresnel_c (Fresnel integrals) -----------------------------------

# S(x) = integral from 0 to x of sin(pi t^2 / 2) dt and C(x) the same with cos
# (DLMF 7.2.7, 7.2.8); both odd, positive for x > 0, and tending to 1/2 like
# 1/2 -+ cos or sin(pi x^2 / 2) / (pi x) (DLMF 7.5.10, 7.5.11, 7.12.2). Up to
# |x| = 20 every quarter (exact in binary), the switch points of the methods in
# use (Cephes' x^2 = 2.5625, scirs2-special's |x| = 6), a few generic points, small
# and tiny |x| where S is pi x^3 / 6 and C is x to double precision, and the
# subnormal doubles; larger |x| in their own datasets, with the looser tolerance a
# rounded phase pi x^2 / 2 needs (as j0_large). Every point comes with its
# negative. docs/fresnel-placement-proposal.md (part 70) has the plan.
_FRESNEL_SMALL_EXTRA = (1.6, 1.6007810593582121, 4.1, 5.95, 6.05, 9.9, 13.7, 19.9)
_FRESNEL_SQRT_MAX = 1.3407807929942596e154  # sqrt(DBL_MAX): x * x overflows above this


def _fresnel_grid() -> list[tuple[float]]:
    dense = [i / 4 for i in range(81)]
    small = [float(f"1e-{k}") for k in range(1, 21)]
    tiny = [float(f"1e-{k}") for k in range(30, 301, 10)] + [5e-324, 1e-310, 2.0**-1022]
    positive = dense + list(_FRESNEL_SMALL_EXTRA) + small + tiny
    return [(x,) for x in sorted(set(positive + [-x for x in positive]))]


def _fresnel_large_grid() -> list[tuple[float]]:
    # Round numbers c 10^k (integers here, so pi x^2 / 2 is a multiple of pi / 2 while
    # x^2 is exact) and numbers with a full mantissa (pi, e, sqrt(2) times 10^k), where
    # the phase is generic; then sparser decades to the largest double, the point where
    # x * x overflows and its neighbours, Cephes' switch to the asymptotic form at
    # 36974, and the infinities.
    positive = set()
    for k in range(1, 21):
        scale = 10.0**k
        positive |= {c * scale for c in (1.0, 3.3, 6.6, math.pi, math.e, math.sqrt(2))}
    for k in range(25, 301, 25):
        positive |= {float(f"1e{k}"), math.pi * float(f"1e{k}")}
    sq = _FRESNEL_SQRT_MAX
    positive |= {36973.9, 36974.0, 36974.1, math.nextafter(sq, 0.0), sq}
    positive |= {math.nextafter(sq, math.inf), 1.7976931348623157e308, math.inf}
    positive = {x for x in positive if x >= 25.0} | {25.0}
    return [(x,) for x in sorted(positive | {-x for x in positive})]


def _fresnel_extra_digits(x: mpmath.mpf) -> int:
    # The phase pi x^2 / 2 has about 2 log10|x| digits before the point. mpmath raises
    # its own precision for them (on the large grid and on 300 random points from 1e5 to
    # 1e300 the doubles agree with and without these digits, so part 70's note that 50
    # plain digits disagree from |x| near 1e25 does not show in doubles), but adding
    # them here keeps the reference from resting on mpmath's internal checks.
    if not mpmath.isfinite(x) or abs(x) <= 1:
        return 0
    return 2 * int(mpmath.ceil(mpmath.log10(abs(x)))) + 10


def _mp_fresnel_s(x: mpmath.mpf) -> mpmath.mpf:
    with mpmath.workdps(mpmath.mp.dps + _fresnel_extra_digits(x)):
        return +mpmath.fresnels(x)


def _mp_fresnel_c(x: mpmath.mpf) -> mpmath.mpf:
    with mpmath.workdps(mpmath.mp.dps + _fresnel_extra_digits(x)):
        return +mpmath.fresnelc(x)


def fresnel_condition(fn, x: float) -> mpmath.mpf:
    """|x f'(x) / f(x)| for f = S or C: f'(x) is sin or cos of pi x^2 / 2."""
    xm = mpmath.mpf(x)
    trig = mpmath.sin if fn is _mp_fresnel_s else mpmath.cos
    with mpmath.workdps(mpmath.mp.dps + _fresnel_extra_digits(xm)):
        return abs(xm * trig(mpmath.pi * xm**2 / 2) / fn(xm))


def fresnel_rounding_loss(fn, x: float) -> mpmath.mpf:
    """The largest relative change of S or C when x moves by one rounding, x (1 +- 2^-53).

    Unlike the condition number this stays bounded at large x, where moving x by a
    rounding can turn the phase pi x^2 / 2 by more than a full turn: the change is then
    at most the oscillation, about 2 / (pi x) against a value near 1/2.
    """
    xm = mpmath.mpf(x)
    u = mpmath.mpf(2) ** -53
    with mpmath.workdps(mpmath.mp.dps + 20):
        v = fn(xm)
        change = max(abs(fn(xm * (1 + d)) - v) for d in (u, -u))
        return change / max(abs(v), mpmath.mpf(2) ** -1022)


_FRESNEL_GRID_DESCRIPTION = (
    "x = 0..20 step 0.25; x in {1.6, 1.6007810593582121, 4.1, 5.95, 6.05, 9.9, 13.7, 19.9}; "
    "10^-k for k = 1..20 and 30..300 step 10; 5e-324, 1e-310 and 2^-1022; each with its "
    "negative"
)
_FRESNEL_LARGE_GRID_DESCRIPTION = (
    "|x| = 25; c 10^k >= 25 for k = 1..20 and c in {1, 3.3, 6.6, pi, e, sqrt(2)}; 10^k and "
    "pi 10^k for k = 25..300 step 25; 36973.9, 36974, 36974.1; sqrt(DBL_MAX) = "
    "1.3407807929942596e154 and its two neighbours (x * x overflows above it); DBL_MAX; "
    "infinity (S and C are 1/2 there); all with both signs"
)

FRESNEL_S = Spec(
    name="fresnel_s",
    description="Fresnel sine integral S(x) = integral from 0 to x of sin(pi t^2/2) dt, |x| <= 20",
    inputs=("x",),
    tolerance=1e-13,
    tolerance_reason=(
        "Rounding a quantity proportional to x to a double changes S by the condition number "
        "|x S'/S| = |x sin(pi x^2/2) / S| times 2^-53. S has no zero but x = 0 (where the "
        "condition number tends to 3); on this grid it is at most 38 (x = 19), so up to "
        "4.3e-15 is unavoidable; 1e-13 allows that plus a few ulps of further arithmetic, as "
        "j0. S(x) is about pi x^3 / 6 for tiny x, so it is subnormal below about "
        "|x| = 1.6e-103 (judged relative to 2.2e-308, conventions)"
    ),
    grid_description=_FRESNEL_GRID_DESCRIPTION,
    grid=_fresnel_grid,
    mpmath_fn=_mp_fresnel_s,
    scipy_name="scipy.special.fresnel (S)",
    scipy_fn=lambda x: sc.fresnel(x)[0],
)

FRESNEL_C = Spec(
    name="fresnel_c",
    description="Fresnel cosine integral C(x) = integral from 0 to x of cos(pi t^2/2) dt, |x| <= 20",
    inputs=("x",),
    tolerance=1e-13,
    tolerance_reason=(
        "As for fresnel_s, with the condition number |x C'/C| = |x cos(pi x^2/2) / C|, which "
        "tends to 1 at x = 0 and is at most 40 on this grid (x = 20), so up to 4.4e-15 is "
        "unavoidable; 1e-13 allows that plus a few ulps of further arithmetic. C(x) is "
        "about x for tiny x, so it is subnormal where x is"
    ),
    grid_description=_FRESNEL_GRID_DESCRIPTION,
    grid=_fresnel_grid,
    mpmath_fn=_mp_fresnel_c,
    scipy_name="scipy.special.fresnel (C)",
    scipy_fn=lambda x: sc.fresnel(x)[1],
)

FRESNEL_S_LARGE = Spec(
    name="fresnel_s_large",
    description="Fresnel sine integral S(x), |x| from 25 to infinity",
    inputs=("x",),
    tolerance=2.5e-8,
    tolerance_reason=(
        "S(x) = 1/2 - f cos(pi x^2/2) - g sin(pi x^2/2) with f about 1/(pi x) (DLMF 7.5.11, "
        "7.12.2): the phase pi x^2/2 cannot be held exactly in a double, so a method that "
        "rounds a quantity proportional to x loses what S changes when x moves to "
        "x (1 +- 2^-53). The condition number |x sin(pi x^2/2) / S| (about 2x) overstates "
        "that at large x, where the change is at most the oscillation 2/(pi x), so the "
        "change itself is the measure: on this grid at most 1.24e-8 (x = 1e8; over all x it "
        "peaks near 1.43e-8, at x about 8.2e7); 2.5e-8 allows 2x the grid's worst, as j0_large. It "
        "is loose for the smaller and the larger |x| here: the report shows each error"
    ),
    grid_description=_FRESNEL_LARGE_GRID_DESCRIPTION,
    grid=_fresnel_large_grid,
    mpmath_fn=_mp_fresnel_s,
    scipy_name="scipy.special.fresnel (S)",
    scipy_fn=lambda x: sc.fresnel(x)[0],
)

FRESNEL_C_LARGE = Spec(
    name="fresnel_c_large",
    description="Fresnel cosine integral C(x), |x| from 25 to infinity",
    inputs=("x",),
    tolerance=2e-8,
    tolerance_reason=(
        "As for fresnel_s_large, with C(x) = 1/2 + f sin(pi x^2/2) - g cos(pi x^2/2) (DLMF "
        "7.5.10): on this grid moving x by a rounding changes C by at most 9.6e-9 (x = "
        "6.6e7; over all x it also peaks near 1.43e-8); 2e-8 allows 2x that. It is loose for the smaller and the larger |x| "
        "here: the report shows each error"
    ),
    grid_description=_FRESNEL_LARGE_GRID_DESCRIPTION,
    grid=_fresnel_large_grid,
    mpmath_fn=_mp_fresnel_c,
    scipy_name="scipy.special.fresnel (C)",
    scipy_fn=lambda x: sc.fresnel(x)[1],
)


# --- standard normal distribution ----------------------------------------------


def _norm_x_grid() -> list[tuple[float]]:
    # x = -40..40 step 0.25 (exact in binary) covers both tails down to complete
    # underflow (the lower tail is subnormal from about -37.52 and 0 below about
    # -38.49) plus +-10^k decades for tiny and huge |x|.
    dense = [i / 4 for i in range(-160, 161)]
    decades = _decades()
    points = sorted(set(dense + decades + [-d for d in decades]))
    return [(x,) for x in points]


def _mp_norm_cdf(x: mpmath.mpf) -> mpmath.mpf:
    # Phi(x) = erfc(-x / sqrt(2)) / 2 (DLMF 7.18 / 26.2.29 of A&S), with the
    # large-argument branch of _mp_erfc for |x| >= sqrt(2) * 1e6.
    return _mp_erfc(-x / mpmath.sqrt(2)) / 2


def _mp_norm_sf(x: mpmath.mpf) -> mpmath.mpf:
    return _mp_norm_cdf(-x)


def norm_cdf_condition(x: float) -> mpmath.mpf:
    """|x phi(x) / Phi(x)|: the relative change of Phi per relative change of x.

    About x^2 in the lower tail (Phi(x) is about phi(x) / |x| there); the
    upper-tail survival function has the same condition number at -x.
    """
    x = mpmath.mpf(x)
    return abs(x * mpmath.npdf(x) / _mp_norm_cdf(x))


NORM_CDF = Spec(
    name="norm_cdf",
    description="Standard normal cumulative distribution function Phi(x) (mean 0, sd 1)",
    inputs=("x",),
    tolerance=4e-13,
    tolerance_reason=(
        "Rounding a quantity proportional to x (such as x / sqrt(2)) to a double changes Phi "
        "by the condition number |x phi(x) / Phi(x)| times 2^-53. In the lower tail the "
        "condition number is about x^2 and reaches 1408 at the last normal result "
        "(x = -37.5), so up to 1.6e-13 is unavoidable for a method that rounds such a "
        "quantity; 4e-13 allows 2x that, as for iv_large. SciPy's worst normal result here "
        "is 1.1e-13 (x = -32.25); it flushes subnormal results at x = -37.75 and -38 to 0. "
        "Results below 2.2e-308 are judged relative to that number (conventions)"
    ),
    grid_description=(
        "x = -40..40 step 0.25, plus +-10^k for k = -300..300 step 10; Phi is subnormal "
        "from about x = -37.52, 0 below about -38.49 and rounds to 1 above about 8.3"
    ),
    grid=_norm_x_grid,
    mpmath_fn=_mp_norm_cdf,
    scipy_name="scipy.stats.norm.cdf",
    scipy_fn=st.norm.cdf,
)

NORM_SF = Spec(
    name="norm_sf",
    description="Standard normal survival function Q(x) = 1 - Phi(x) = Phi(-x) (mean 0, sd 1)",
    inputs=("x",),
    tolerance=4e-13,
    tolerance_reason=(
        "Q(x) = Phi(-x), so the reasoning of norm_cdf applies mirrored: the condition number "
        "|x phi(x) / Q(x)| is about x^2 in the upper tail and reaches 1408 at x = 37.5, so up "
        "to 1.6e-13 is unavoidable; 4e-13 allows 2x that. SciPy's worst normal result here is "
        "1.1e-13 (x = 32.25)"
    ),
    grid_description=(
        "x = -40..40 step 0.25, plus +-10^k for k = -300..300 step 10 (the norm_cdf grid); "
        "Q is subnormal from about x = 37.52, 0 above about 38.49 and rounds to 1 below "
        "about -8.3"
    ),
    grid=_norm_x_grid,
    mpmath_fn=_mp_norm_sf,
    scipy_name="scipy.stats.norm.sf",
    scipy_fn=st.norm.sf,
)


def _norm_ppf_grid() -> list[tuple[float]]:
    # Both tails (p = 10^-k and the doubles nearest 1 - 10^-k), the smallest
    # subnormal, the bulk in steps of 1/64 (exact), and points just off 1/2.
    tail = [float(f"1e-{k}") for k in range(1, 21)] + [float(f"1e-{k}") for k in range(30, 301, 10)]
    upper = [1 - float(f"1e-{k}") for k in range(1, 17)]
    bulk = [i / 64 for i in range(65)]
    near_half = [0.5 + s * float(f"1e-{k}") for k in (5, 10, 15) for s in (-1, 1)]
    extremes = [5e-324, 1e-310, 2.0**-1022]
    return [(p,) for p in sorted(set(tail + upper + bulk + near_half + extremes))]


def _norm_ppf_tags(p: float) -> list[str]:
    # The quantile is -inf at p = 0 and +inf at p = 1.
    return [POLE] if p in (0.0, 1.0) else []


def _mp_norm_ppf(p: mpmath.mpf) -> mpmath.mpf:
    """The x with Phi(x) = p, by Newton's method on log Phi (0 < p < 1).

    p is an exact double, so 1 - p is exact at any working precision above 53
    bits and the upper half uses the symmetry ppf(p) = -ppf(1 - p).
    """
    if p == mpmath.mpf(1) / 2:
        return mpmath.mpf(0)
    if p > mpmath.mpf(1) / 2:
        return -_mp_norm_ppf(1 - p)
    # Start from A&S 26.2.23 (error below 4.5e-4) and iterate
    # x <- x - (log Phi(x) - log p) Phi(x) / phi(x), which converges
    # quadratically from this start.
    t = mpmath.sqrt(-2 * mpmath.log(p))
    x = -(
        t
        - (2.515517 + 0.802853 * t + 0.010328 * t**2)
        / (1 + 1.432788 * t + 0.189269 * t**2 + 0.001308 * t**3)
    )
    # The iteration runs 20 digits above the caller's precision, so the stopping
    # test 10^-(dps + 5) is reachable and the result is good to the caller's.
    eps = mpmath.mpf(10) ** (-mpmath.mp.dps - 5)
    with mpmath.extradps(20):
        log_p = mpmath.log(p)
        for _ in range(100):
            cdf = _mp_norm_cdf(x)
            step = (mpmath.log(cdf) - log_p) * cdf / mpmath.npdf(x)
            x -= step
            if abs(step) <= eps * abs(x):
                return x
    raise ArithmeticError(f"norm_ppf({p}) did not converge")


NORM_PPF = Spec(
    name="norm_ppf",
    description="Standard normal quantile function Phi^-1(p) (mean 0, sd 1)",
    inputs=("p",),
    tolerance=1e-13,
    tolerance_reason=(
        "The input p is an exact double and the quantities a quantile method needs, p - 1/2 "
        "(exact for 1/4 <= p <= 1 by Sterbenz's lemma), 1 - p (exact for p >= 1/2) and "
        "log p, are exact or correctly rounded, so nothing beyond a few ulps of arithmetic is "
        "unavoidable (Wichura's AS 241 reaches about 1e-16). The quantile is "
        "ill-conditioned in p near p = 1/2 (|p / (x phi(x))| grows without bound) but that "
        "only matters for an inexact p. 1e-13 as for the other functions; SciPy's worst on "
        "this grid is 2.1e-16"
    ),
    grid_description=(
        "p = 10^-k for k = 1..20 and 30..300 step 10, the doubles nearest 1 - 10^-k for "
        "k = 1..16, i/64 for i = 0..64, 1/2 +- 10^-k for k = 5, 10, 15, and 5e-324, 1e-310, "
        "2^-1022; p = 0 and p = 1 are tagged pole (the quantile is -inf and +inf)"
    ),
    grid=_norm_ppf_grid,
    mpmath_fn=_mp_norm_ppf,
    scipy_name="scipy.stats.norm.ppf",
    scipy_fn=st.norm.ppf,
    input_tags=_norm_ppf_tags,
)


def _mp_norm_isf(q: mpmath.mpf) -> mpmath.mpf:
    """The x with Q(x) = 1 - Phi(x) = q: by symmetry -Phi^-1(q), so 1 - q is never formed."""
    return -_mp_norm_ppf(q)


NORM_ISF = Spec(
    name="norm_isf",
    description="Standard normal inverse survival function, the x with Q(x) = 1 - Phi(x) = q",
    inputs=("q",),
    tolerance=1e-13,
    tolerance_reason=(
        "isf(q) = -ppf(q) and the grid is norm_ppf's, so its reason and tolerance apply. SciPy's "
        "worst error is 2.1e-16"
    ),
    grid_description=(
        "the norm_ppf probabilities, as upper tails: q = 10^-k for k = 1..20 and 30..300 step 10, "
        "the doubles nearest 1 - 10^-k for k = 1..16, i/64 for i = 0..64, 1/2 +- 10^-k for k = 5, "
        "10, 15, and 5e-324, 1e-310, 2^-1022; q = 0 and q = 1 are tagged pole (+inf and -inf)"
    ),
    grid=_norm_ppf_grid,
    mpmath_fn=_mp_norm_isf,
    scipy_name="scipy.stats.norm.isf",
    scipy_fn=st.norm.isf,
    input_tags=_norm_ppf_tags,
)


def _mp_norm_logcdf(x: mpmath.mpf) -> mpmath.mpf:
    """log Phi(x): from Phi itself for x <= 0, and as log(1 - Q(x)) above, where Phi rounds
    to 1 long before the logarithm, about -Q(x), is 0 as a double."""
    if x <= 0:
        return mpmath.log(_mp_norm_cdf(x))
    return mpmath.log1p(-_mp_norm_sf(x))


def norm_logcdf_condition(x: float) -> mpmath.mpf:
    """|x phi(x) / (Phi(x) log Phi(x))|: the relative change of log Phi per relative change of
    x. About x^2 for large x (log Phi is about -Q there) and 2 for x far below 0 (-x^2 / 2)."""
    x = mpmath.mpf(x)
    return abs(x * mpmath.npdf(x) / (_mp_norm_cdf(x) * _mp_norm_logcdf(x)))


NORM_LOGCDF = Spec(
    name="norm_logcdf",
    description="Logarithm of the standard normal cumulative distribution function, log Phi(x)",
    inputs=("x",),
    tolerance=4e-13,
    tolerance_reason=(
        "For large x the value is about -Q(x), so norm_sf's reason and tolerance apply: the "
        "condition number |x phi(x) / (Phi(x) log Phi(x))| reaches 1408 at x = 37.5, the last "
        "quarter with a normal result, so up to 1.6e-13 is unavoidable and 4e-13 allows 2x that. "
        "It falls to 2 for x far below 0, where the value is about -x^2 / 2 (tested). Results "
        "above -2.2e-308 are judged relative to that number (conventions). SciPy gives 0 at 37.75, "
        "38 and 38.25, where the value is subnormal; its worst error elsewhere is 1.1e-13"
    ),
    grid_description=(
        "the norm_cdf grid: x = -40..40 step 0.25, plus +-10^k for k = -300..300 step 10; the "
        "value is subnormal from about x = 37.52 and 0 above about 38.49; below about -1.9e154 it "
        "is under the lowest double (tagged overflow)"
    ),
    grid=_norm_x_grid,
    mpmath_fn=_mp_norm_logcdf,
    scipy_name="scipy.stats.norm.logcdf",
    scipy_fn=st.norm.logcdf,
)


def _norm_pdf_grid() -> list[tuple[float]]:
    # The norm_cdf grid, where x^2 is exact for the quarters; tenths, whose
    # squares are not; the edge where the density becomes subnormal (37.52) and
    # 0 (38.57); and the ends of the doubles (x^2 / 2 overflows above 1.89e154).
    tenths = [i / 10 for i in range(1, 400, 3)]
    edge = [37.51, 37.52, 37.6, 37.8, 38.1, 38.4, 38.5, 38.56, 38.57, 38.6]
    extremes = [5e-324, 1e-310, 2.0**-1022, 1.3e154, 1.35e154, 1.89e154, 1.9e154, _T_MAX]
    half = [*tenths, *edge, *extremes]
    points = {x for (x,) in _norm_x_grid()} | set(half) | {-x for x in half}
    return [(x,) for x in sorted(points)]


def _mp_norm_logpdf(x: mpmath.mpf) -> mpmath.mpf:
    """log phi(x) = -x^2 / 2 - log(2 pi) / 2; both terms are negative, so nothing cancels."""
    return -(x * x + mpmath.log(2 * mpmath.pi)) / 2


def _mp_norm_pdf(x: mpmath.mpf) -> mpmath.mpf:
    # phi(x) = exp(-x^2 / 2) / sqrt(2 pi) (A&S 26.2.1), with 60 extra bits for
    # the exponent, which reaches 745 before the result rounds to 0.
    with mpmath.extraprec(60):
        return mpmath.exp(-x * x / 2) / mpmath.sqrt(2 * mpmath.pi)


_NORM_PDF_GRID_DESCRIPTION = (
    "x = -40..40 step 0.25 and +-10^k for k = -300..300 step 10 (the norm_cdf grid), plus "
    "+-{0.1, 0.4, ..., 39.7}, +-{37.51, 37.52, 37.6, 37.8, 38.1, 38.4, 38.5, 38.56, 38.57, "
    "38.6} and +-{5e-324, 1e-310, 2^-1022, 1.3e154, 1.35e154, 1.89e154, 1.9e154, the largest "
    "double}"
)

NORM_PDF = Spec(
    name="norm_pdf",
    description="Standard normal density phi(x) = exp(-x^2 / 2) / sqrt(2 pi) (mean 0, sd 1)",
    inputs=("x",),
    tolerance=1e-13,
    tolerance_reason=(
        "Merely rounding x^2 / 2 to a double costs up to x^2 / 2 * 2^-53 relative error, about "
        "7.9e-14 at |x| = 37.5, where the density becomes subnormal (tested); 1e-13 accepts "
        "that unavoidable loss and nothing more, as for erfc. Results below 2.2e-308 are "
        "judged relative to that number (conventions)"
    ),
    grid_description=(
        f"{_NORM_PDF_GRID_DESCRIPTION}; the density is subnormal from about |x| = 37.52 and 0 "
        "above about 38.57"
    ),
    grid=_norm_pdf_grid,
    mpmath_fn=_mp_norm_pdf,
    scipy_name="scipy.stats.norm.pdf",
    scipy_fn=st.norm.pdf,
)

NORM_LOGPDF = Spec(
    name="norm_logpdf",
    description="Logarithm of the standard normal density, -x^2 / 2 - log(2 pi) / 2",
    inputs=("x",),
    tolerance=1e-13,
    tolerance_reason=(
        "Both terms, x^2 / 2 and log(2 pi) / 2 = 0.919, have the same sign, so nothing cancels "
        "and the value is never near 0: a few ulps of arithmetic are all a sound method "
        "needs. 1e-13 as for the other functions"
    ),
    grid_description=(
        f"{_NORM_PDF_GRID_DESCRIPTION}; where x^2 / 2 exceeds the largest double (|x| above "
        "about 1.896e154) the point is tagged overflow"
    ),
    grid=_norm_pdf_grid,
    mpmath_fn=_mp_norm_logpdf,
    scipy_name="scipy.stats.norm.logpdf",
    scipy_fn=st.norm.logpdf,
)


# --- Student's t distribution ------------------------------------------------

# Degrees of freedom: heavy tails (0.1 .. 2.5), small integers, and large values
# where t approaches the standard normal.
_T_MAX = 1.7976931348623157e308  # the largest double
_T_DF = (0.1, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 7.5, 10.0, 20.0, 50.0, 100.0,
         1e3, 1e4, 1e5, 1e6, 1e8)  # fmt: skip
_T_X = (1e-300, 1e-10, 0.01, 0.1, 0.25, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 7.5, 10.0,
        15.0, 20.0, 30.0, 40.0, 100.0, 1e3, 1e5, 1e10, 1e20, 1e50, 1e100, 1e300)  # fmt: skip


def _t_x_grid() -> list[tuple[float, float]]:
    xs = sorted({0.0, *_T_X, *(-x for x in _T_X)})
    return [(df, x) for df in _T_DF for x in xs]


def _mp_betainc_cf(a: mpmath.mpf, b: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    """I_x(a, b) for 0 < x < 1 by the continued fraction DLMF 8.17.22,

        I_x(a, b) = x^a (1-x)^b / (a B(a, b)) * 1 / (1 + d_1 / (1 + d_2 / (1 + ...))),

    d_(2m+1) = -(a+m)(a+b+m) x / ((a+2m)(a+2m+1)), d_(2m) = m(b-m) x / ((a+2m-1)(a+2m)),
    evaluated with the modified Lentz method for x <= (a+1)/(a+b+2), where it
    converges fast, and through I_x(a, b) = 1 - I_(1-x)(b, a) otherwise.

    The t datasets use it instead of _mp_betainc, whose series needs about
    1/(1-x) terms (1e8 for df = 1e8 at |t| = 1), and instead of mpmath.betainc,
    whose hypergeometric evaluation fails to converge for df >= 1e5. Tested
    against both and against closed forms in tests/test_functions.py.
    """
    y = mpmath.fsub(1, x, exact=True)
    if x > (a + 1) / (a + b + 2):
        return 1 - _mp_betainc_cf(b, a, y)
    eps = mpmath.mpf(2) ** (-mpmath.mp.prec - 10)
    tiny = mpmath.mpf(2) ** (-10 * mpmath.mp.prec)
    with mpmath.extraprec(30):
        f = c = mpmath.mpf(1)
        d = mpmath.mpf(0)
        for n in range(1, 10**7):
            m = n // 2
            if n % 2:
                term = -(a + m) * (a + b + m) * x / ((a + 2 * m) * (a + 2 * m + 1))
            else:
                term = m * (b - m) * x / ((a + 2 * m - 1) * (a + 2 * m))
            d = 1 + term * d
            d = 1 / (d if d != 0 else tiny)
            c = 1 + term / c
            c = c if c != 0 else tiny
            delta = c * d
            f *= delta
            if abs(delta - 1) < eps:
                break
        else:
            raise ArithmeticError(f"betainc continued fraction ({a}, {b}, {x}) did not converge")
        # f converges to 1 + d_1 / (1 + d_2 / (1 + ...)) (Lentz from b_0 = 1).
        return x**a * y**b / (a * mpmath.beta(a, b)) / f


def _mp_t_lower_tail(df: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    """F(-|x|) for the t distribution with df degrees of freedom (A&S 26.7.1,
    DLMF 8.17.2): F(-|x|) = I_h(df/2, 1/2) / 2 with h = df / (df + x^2).

    h is exact at the working precision for exact double inputs except when
    x^2 / df is below the precision (then F rounds to 1/2 as a double anyway);
    z = 1 - h = x^2 / (df + x^2) is passed separately, so the complement
    I_h(a, b) = 1 - I_z(b, a), taken where h is above the mean, never forms
    1 minus a number near 1.
    """
    if x == 0:
        return mpmath.mpf(1) / 2
    half = mpmath.mpf(1) / 2
    a = df / 2
    x2 = x * x
    h = df / (df + x2)
    z = x2 / (df + x2)
    if h > (a + 1) / (a + half + 2):
        return (1 - _mp_betainc_cf(half, a, z)) / 2
    return _mp_betainc_cf(a, half, h) / 2


def _mp_t_cdf(df: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    tail = _mp_t_lower_tail(df, x)
    return tail if x <= 0 else 1 - tail


def _mp_t_sf(df: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    return _mp_t_cdf(df, -x)


def _mp_t_pdf(df: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    # A&S 26.7.1.
    return (1 + x * x / df) ** (-(df + 1) / 2) / (mpmath.sqrt(df) * mpmath.beta(df / 2, 0.5))


def t_cdf_condition(df: float, x: float) -> mpmath.mpf:
    """|x f(x) / F(x)|: the relative change of F per relative change of x.

    About x^2 where t is close to normal and tends to df in the power-law tail
    (F(x) is about C |x|^-df there); the survival function has the same
    condition number at -x.
    """
    df, x = mpmath.mpf(df), mpmath.mpf(x)
    return abs(x * _mp_t_pdf(df, x) / _mp_t_cdf(df, x))


def _t_ppf_grid() -> list[tuple[float, float]]:
    # Both tails (p = 10^-k and the doubles nearest 1 - 10^-k), the smallest
    # subnormal, the bulk, and points just off 1/2; p = 0 and 1 are poles.
    lower = [5e-324, 1e-300, 1e-100, 1e-50, 1e-20, 1e-10, 1e-5, 1e-3, 0.01, 0.05, 0.1, 0.25, 0.4]
    upper = [0.6, 0.75, 0.9, 0.95, 0.99, 0.999, 1 - 1e-5, 1 - 1e-10, 1 - 1e-15]
    middle = [0.5 - 1e-10, 0.5, 0.5 + 1e-10]
    ps = sorted({0.0, 1.0, *lower, *middle, *upper})
    return [(df, p) for df in _T_DF for p in ps]


def _t_ppf_tags(df: float, p: float) -> list[str]:
    # The quantile is -inf at p = 0 and +inf at p = 1.
    return [POLE] if p in (0.0, 1.0) else []


def _mp_t_ppf(df: mpmath.mpf, p: mpmath.mpf) -> mpmath.mpf:
    """The x with F(x) = p (0 < p < 1), by Newton's method on log F(-e^u).

    p is an exact double, so 1 - p is exact at any working precision above 53
    bits and the upper half uses the symmetry ppf(p) = -ppf(1 - p). In u =
    log|x| the function log F(-e^u) is smooth and decreasing, with derivative
    -|x| f(x) / F(x) (the condition number); bisection brackets the root to
    within 1e-3 and Newton's method then converges quadratically.
    """
    half = mpmath.mpf(1) / 2
    if p == half:
        return mpmath.mpf(0)
    if p > half:
        return -_mp_t_ppf(df, 1 - p)
    eps = mpmath.mpf(10) ** (-mpmath.mp.dps - 5)
    with mpmath.extradps(20):
        log_p = mpmath.log(p)

        def g(u: mpmath.mpf) -> mpmath.mpf:
            return mpmath.log(_mp_t_lower_tail(df, mpmath.exp(u))) - log_p

        lo, hi = mpmath.mpf(-1), mpmath.mpf(1)
        while g(lo) <= 0:
            lo *= 2
        while g(hi) >= 0:
            hi *= 2
        while hi - lo > mpmath.mpf(1) / 1000:
            mid = (lo + hi) / 2
            if g(mid) > 0:
                lo = mid
            else:
                hi = mid
        u = (lo + hi) / 2
        for _ in range(100):
            x = mpmath.exp(u)
            slope = -x * _mp_t_pdf(df, x) / _mp_t_lower_tail(df, x)
            step = g(u) / slope
            u -= step
            if abs(step) <= eps:
                return -mpmath.exp(u)
    raise ArithmeticError(f"t_ppf({df}, {p}) did not converge")


_T_DF_DESCRIPTION = (
    "df in {0.1, 0.5, 1, 1.5, 2, 2.5, 3, 4, 5, 7.5, 10, 20, 50, 100, 1e3, 1e4, 1e5, 1e6, 1e8}"
)

T_CDF = Spec(
    name="t_cdf",
    description="Student's t cumulative distribution function F(x; df) (location 0, scale 1)",
    inputs=("df", "x"),
    tolerance=2e-13,
    tolerance_reason=(
        "Rounding a quantity proportional to x or x^2 (such as x^2 / df) to a double changes F "
        "by the condition number |x f(x) / F(x)| times 2^-53. It is about x^2 where t is close "
        "to normal and tends to df in the power-law tail; its largest value at a normal result "
        "on this grid is 901 (df = 1e8, x = -30), so up to 1.0e-13 is unavoidable for a method "
        "that rounds such a quantity; 2e-13 allows about 2x that, as for norm_cdf. SciPy's worst "
        "error here is 1.03e-13 (df = 1e4, x = -30), except that it returns 0.5 at x = +-1e-10 "
        "for df = 1 (error 6.4e-11) and 0 at x = -1e300 for df <= 1. Results below 2.2e-308 "
        "are judged relative to that number (conventions)"
    ),
    grid_description=(
        f"{_T_DF_DESCRIPTION} x x = 0 and +-{{1e-300, 1e-10, 0.01, 0.1, 0.25, 0.5, 1, 1.5, 2, "
        "3, 4, 5, 7.5, 10, 15, 20, 30, 40, 100, 1e3, 1e5, 1e10, 1e20, 1e50, 1e100, 1e300}; the "
        "lower tail decays like |x|^-df, so it is 0 as a double for large |x| unless df is small"
    ),
    grid=_t_x_grid,
    mpmath_fn=_mp_t_cdf,
    scipy_name="scipy.stats.t.cdf",
    scipy_fn=lambda df, x: st.t.cdf(x, df),
)

T_SF = Spec(
    name="t_sf",
    description="Student's t survival function 1 - F(x; df) = F(-x; df) (location 0, scale 1)",
    inputs=("df", "x"),
    tolerance=2e-13,
    tolerance_reason=(
        "1 - F(x) = F(-x) and the grid is symmetric, so the reasoning of t_cdf applies "
        "mirrored: the condition number |x f(x) / (1 - F(x))| reaches 901 at a normal result "
        "(df = 1e8, x = 30), so up to 1.0e-13 is unavoidable; 2e-13 allows about 2x that. SciPy's "
        "worst error here is 1.03e-13 (df = 1e4, x = 30), except that it returns 0.5 at "
        "x = +-1e-10 for df = 1 and 0 at x = 1e300 for df <= 1"
    ),
    grid_description=f"the t_cdf grid ({_T_DF_DESCRIPTION} x 53 values of x)",
    grid=_t_x_grid,
    mpmath_fn=_mp_t_sf,
    scipy_name="scipy.stats.t.sf",
    scipy_fn=lambda df, x: st.t.sf(x, df),
)

T_PPF = Spec(
    name="t_ppf",
    description="Student's t quantile function F^-1(p; df) (location 0, scale 1)",
    inputs=("df", "p"),
    tolerance=2e-13,
    tolerance_reason=(
        "p and df are exact doubles and 1 - p is exact for p >= 1/2, but in the tail the "
        "quantile is |x| = exp(L) with L = log|x| of the order of log(1/p) / df; rounding L "
        "(or 1/df, which multiplies it) to a double changes x by |L| times 2^-53. The largest "
        "|L| at a finite, normal quantile on this grid is 689.6 (df = 1, p = 1e-300, "
        "x = -3.2e299), so up to 7.7e-14 is unavoidable; 2e-13 allows 2.6x that and matches "
        "t_cdf. SciPy's worst error at the points it gets within tolerance is 1.3e-14; it fails "
        "36 points: up to 4.3e-7 off at p = 1/2 +- 1e-10 for 1 <= df <= 20 (0 for df = 4), "
        "5e-4 to 9e-4 off at p = 5e-324 for df >= 1000, +inf (wrong sign) at p = 5e-324 for "
        "2.5 <= df <= 100 (also at 1e-300 for df <= 10), and quantiles capped near -1e153 for "
        "df <= 1.5"
    ),
    grid_description=(
        f"{_T_DF_DESCRIPTION} x p in {{0, 5e-324, 1e-300, 1e-100, 1e-50, 1e-20, 1e-10, 1e-5, "
        "1e-3, 0.01, 0.05, 0.1, 0.25, 0.4, 1/2 - 1e-10, 1/2, 1/2 + 1e-10, 0.6, 0.75, 0.9, 0.95, "
        "0.99, 0.999, and the doubles nearest 1 - 1e-5, 1 - 1e-10, 1 - 1e-15, 1}; p = 0 and 1 "
        "are tagged pole (the quantile is -inf and +inf); quantiles beyond the largest double "
        "(df <= 1 with tiny p) are tagged overflow"
    ),
    grid=_t_ppf_grid,
    mpmath_fn=_mp_t_ppf,
    scipy_name="scipy.stats.t.ppf",
    scipy_fn=lambda df, p: st.t.ppf(p, df),
    input_tags=_t_ppf_tags,
)

# --- t_pdf and t_logpdf ----------------------------------------------------------

# The t_cdf degrees of freedom, plus very small ones, whose density is still a
# normal double at |x| = 1e300, and very large ones around the point (1e8) where
# a method may switch to the normal density.
_T_PDF_DF = (1e-5, 0.01, *_T_DF, 0.7, 30.0, 300.0, 1e7, 1e9, 1e10, 1e12, 1e16, 1e20)
# The t_cdf |x|, plus the edge where x^2 overflows (1.34e154), the ends of the
# doubles and the normal tail (large df).
_T_PDF_X = (*_T_X, 5e-324, 1e-310, 7.0, 25.0, 35.0, 38.0, 1e4, 1e8, 1e15, 1e30, 1e75, 1e150,
            1.3e154, 1.35e154, 1e155, 1e200, 1e250, _T_MAX)  # fmt: skip


def _t_pdf_grid() -> list[tuple[float, float]]:
    # The density is even in x; four negative values check that a crate's is too.
    xs = sorted({0.0, *_T_PDF_X, -0.5, -5.0, -1e10, -1e200})
    return [(df, x) for df in sorted(_T_PDF_DF) for x in xs]


def _mp_t_logpdf(df: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    """log f(x; df) = log Gamma((df + 1) / 2) - log Gamma(df / 2) - log(df pi) / 2
    - (df + 1) / 2 log(1 + x^2 / df) (A&S 26.7.1).

    The two log-gamma values reach df log(df) / 2 (2.3e21 at df = 1e20) and
    differ by about log(df) / 2; 40 extra digits keep the difference far beyond
    the working precision.
    """
    with mpmath.extradps(40):
        ratio = mpmath.loggamma((df + 1) / 2) - mpmath.loggamma(df / 2)
        return ratio - mpmath.log(df * mpmath.pi) / 2 - (df + 1) / 2 * mpmath.log1p(x * x / df)


def _mp_t_density(df: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    with mpmath.extradps(20):
        return mpmath.exp(_mp_t_logpdf(df, x))


_T_PDF_GRID_DESCRIPTION = (
    "df in {1e-5, 0.01, 0.1, 0.5, 0.7, 1, 1.5, 2, 2.5, 3, 4, 5, 7.5, 10, 20, 30, 50, 100, 300, "
    "1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10, 1e12, 1e16, 1e20} x x in {0, 5e-324, 1e-310, "
    "1e-300, 1e-10, 0.01, 0.1, 0.25, 0.5, 1, 1.5, 2, 3, 4, 5, 7, 7.5, 10, 15, 20, 25, 30, 35, "
    "38, 40, 100, 1e3, 1e4, 1e5, 1e8, 1e10, 1e15, 1e20, 1e30, 1e50, 1e75, 1e100, 1e150, "
    "1.3e154, 1.35e154, 1e155, 1e200, 1e250, 1e300, the largest double, -0.5, -5, -1e10, "
    "-1e200}"
)

T_PDF = Spec(
    name="t_pdf",
    description="Student's t density f(x; df) (location 0, scale 1)",
    inputs=("df", "x"),
    tolerance=2e-13,
    tolerance_reason=(
        "df and x are exact. A careful method forms log f to within a few ulps of itself (the "
        "ratio of the two gamma functions without cancellation, x^2 / df through log1p, and "
        "2 log|x| where x^2 would overflow) and exponentiates it, so the relative error is "
        "about |log f| 2^-53: at most 7.9e-14 at a normal result (|log f| <= 708.4; tested). "
        "2e-13 as for poisson_pmf. Subtracting two log-gamma values loses about df log(df) / 2 "
        "times 2^-53. Results below 2.2e-308 are judged relative to that number (conventions)"
    ),
    grid_description=_T_PDF_GRID_DESCRIPTION,
    grid=_t_pdf_grid,
    mpmath_fn=_mp_t_density,
    scipy_name="scipy.stats.t.pdf",
    scipy_fn=lambda df, x: st.t.pdf(x, df),
)

T_LOGPDF = Spec(
    name="t_logpdf",
    description="Logarithm of Student's t density (location 0, scale 1)",
    inputs=("df", "x"),
    tolerance=1e-13,
    tolerance_reason=(
        "df and x are exact and a careful method (as for t_pdf) is within a few ulps. The value "
        "is never near 0: the density is at most 1 / sqrt(2 pi), so log f <= -0.918 (tested), "
        "and both terms, log f(0) and -(df + 1) / 2 log(1 + x^2 / df), are negative. 1e-13 as "
        "for the other functions"
    ),
    grid_description=_T_PDF_GRID_DESCRIPTION,
    grid=_t_pdf_grid,
    mpmath_fn=_mp_t_logpdf,
    scipy_name="scipy.stats.t.logpdf",
    scipy_fn=lambda df, x: st.t.logpdf(x, df),
)


# --- gamma distribution (shape a, rate 1) -------------------------------------

# Shapes: below 1 (density infinite at 0), small integers and half-integers
# (chi-squared with df = 2a), and large a where the distribution is close to
# normal with mean a and sd sqrt(a).
_GAMMA_A = (0.01, 0.1, 0.5, 1.0, 1.5, 2.0, 3.0, 5.0, 10.0, 20.0, 50.0, 100.0,
            1e3, 1e4, 1e5, 1e6)  # fmt: skip
_GAMMA_X = (0.0, 1e-300, 1e-100, 1e-20, 1e-10, 1e-5, 1e-3, 0.01, 0.1, 0.5, 1.0, 2.0,
            5.0, 10.0, 20.0, 50.0, 100.0, 200.0, 500.0, 700.0, 750.0, 1e3, 1e4, 1e5,
            1e6, 1e7, 1e10, 1e300)  # fmt: skip
# Points a + k sqrt(a) (rounded to doubles) across the bulk and both tails.
_GAMMA_K = (-30, -10, -3, -1, 1, 3, 10, 30)


def _gamma_x_grid() -> list[tuple[float, float]]:
    points = set()
    for a in _GAMMA_A:
        points.update((a, x) for x in _GAMMA_X)
        points.update((a, x) for k in _GAMMA_K if (x := a + k * math.sqrt(a)) > 0)
    return sorted(points)


def _mp_gamma_prefix(a: mpmath.mpf, x: mpmath.mpf, shift: int) -> mpmath.mpf:
    # x^a e^-x / Gamma(a + shift), formed from its logarithm. The terms of the
    # logarithm reach 1.4e7 (a = 1e6) and cancel to about -k^2 / 2, so the
    # caller's 60 extra bits keep the result far beyond the working precision.
    return mpmath.exp(a * mpmath.log(x) - x - mpmath.loggamma(a + shift))


def _mp_gamma_lower_series(a: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    """P(a, x) by the positive-term series DLMF 8.7.1 / 8.11.4,

        P(a, x) = x^a e^-x / Gamma(a + 1) * sum_k x^k / ((a + 1) ... (a + k)).

    Every term is positive, so there is no cancellation; the terms shrink once
    a + k > x. Used for x < a + 1, where about sqrt(a) * 15 terms suffice.
    """
    eps = mpmath.mpf(2) ** (-mpmath.mp.prec - 10)
    with mpmath.extraprec(60):
        term = total = mpmath.mpf(1)
        n = 0
        while True:
            n += 1
            term *= x / (a + n)
            total += term
            if a + n > x and term < eps * total:
                return _mp_gamma_prefix(a, x, 1) * total


def _mp_gamma_upper_cf(a: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    """Q(a, x) by the continued fraction DLMF 8.9.2 (Legendre), in the even form

        Q(a, x) = x^a e^-x / Gamma(a) * 1 / (x + 1 - a - 1 (1 - a) / (x + 3 - a - 2 (2 - a) / ...)),

    evaluated with the modified Lentz method. Used for x >= a + 1, where it
    converges fast (about sqrt(a) * 10 steps near the mean).
    """
    eps = mpmath.mpf(2) ** (-mpmath.mp.prec - 10)
    tiny = mpmath.mpf(2) ** (-10 * mpmath.mp.prec)
    with mpmath.extraprec(60):
        b = x + 1 - a
        c = 1 / tiny
        d = 1 / b
        f = d
        for n in range(1, 10**7):
            an = -n * (n - a)
            b += 2
            d = an * d + b
            d = 1 / (d if d != 0 else tiny)
            c = b + an / c
            c = c if c != 0 else tiny
            delta = c * d
            f *= delta
            if abs(delta - 1) < eps:
                return _mp_gamma_prefix(a, x, 0) * f
    raise ArithmeticError(f"gamma continued fraction ({a}, {x}) did not converge")


def _mp_gamma_cdf(a: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    """P(a, x), the gamma distribution's cdf at x (shape a, rate 1).

    mpmath.gammainc fails to converge for a = 1e6 near the mean ("series
    converges too slowly"), so the dataset uses its own two routes, tested
    against mpmath.gammainc, finite sums and closed forms. The complements
    1 - Q and 1 - P are taken only where they are not small (x >= a + 1 and
    x < a + 1), so no digits are lost beyond the 60 extra bits.
    """
    if x == 0:
        return mpmath.mpf(0)
    if x < a + 1:
        return _mp_gamma_lower_series(a, x)
    return 1 - _mp_gamma_upper_cf(a, x)


def _mp_gamma_sf(a: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    """Q(a, x) = 1 - P(a, x), the survival function (shape a, rate 1)."""
    if x == 0:
        return mpmath.mpf(1)
    if x < a + 1:
        return 1 - _mp_gamma_lower_series(a, x)
    return _mp_gamma_upper_cf(a, x)


def _mp_gamma_pdf(a: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    return mpmath.exp((a - 1) * mpmath.log(x) - x - mpmath.loggamma(a))


def gamma_cdf_condition(a: float, x: float) -> mpmath.mpf:
    """|x f(x) / P(a, x)|: the relative change of P per relative change of x.

    About a in the lower tail (P is about x^a / Gamma(a + 1)) and about
    k sqrt(a) at x = a - k sqrt(a) for large a.
    """
    a, x = mpmath.mpf(a), mpmath.mpf(x)
    return abs(x * _mp_gamma_pdf(a, x) / _mp_gamma_cdf(a, x))


def gamma_sf_condition(a: float, x: float) -> mpmath.mpf:
    """|x f(x) / Q(a, x)|: about x in the upper tail (Q is about x^(a-1) e^-x / Gamma(a))."""
    a, x = mpmath.mpf(a), mpmath.mpf(x)
    return abs(x * _mp_gamma_pdf(a, x) / _mp_gamma_sf(a, x))


def _gamma_ppf_grid() -> list[tuple[float, float]]:
    # The t_ppf probabilities: both tails, the smallest subnormal, the bulk
    # and 1/2 +- 1e-10; p = 0 and 1 are poles.
    lower = [5e-324, 1e-300, 1e-100, 1e-50, 1e-20, 1e-10, 1e-5, 1e-3, 0.01, 0.05, 0.1, 0.25, 0.4]
    upper = [0.6, 0.75, 0.9, 0.95, 0.99, 0.999, 1 - 1e-5, 1 - 1e-10, 1 - 1e-15]
    middle = [0.5 - 1e-10, 0.5, 0.5 + 1e-10]
    ps = sorted({0.0, 1.0, *lower, *middle, *upper})
    return [(a, p) for a in _GAMMA_A for p in ps]


def _gamma_ppf_tags(a: float, p: float) -> list[str]:
    # The quantile is +inf at p = 1. At p = 0 it is 0, the end of the support:
    # a finite value, so not a pole (a crate returning 0 there is right).
    return [POLE] if p == 1.0 else []


def _mp_gamma_ppf(a: mpmath.mpf, p: mpmath.mpf) -> mpmath.mpf:
    """The x with P(a, x) = p (0 <= p < 1): _mp_gamma_quantile on the lower tail
    for p <= 1/2 and on the upper tail, 1 - p (exact for a double p at any
    working precision above 53 bits), above. ppf(0) = 0."""
    if p == 0:
        return mpmath.mpf(0)
    lower = p <= mpmath.mpf(1) / 2
    with mpmath.extradps(20):
        z = -mpmath.sqrt(2) * mpmath.erfinv(1 - 2 * p)  # the normal quantile
    return _mp_gamma_quantile(a, p if lower else 1 - p, lower, z)


# The digits that _mp_gamma_quantile and _mp_betaincinv_logit bracket and
# bisect with. That stage only has to find the root to within 1e-3; Newton's
# method then runs at the full precision, so this changes the time a dataset
# takes (to about half), not its values.
_BRACKET_DPS = 30


def _mp_gamma_quantile(a: mpmath.mpf, q: mpmath.mpf, lower: bool, z: mpmath.mpf) -> mpmath.mpf:
    """The x with P(a, x) = q (lower) or Q(a, x) = q (upper), 0 < q <= 1/2, by
    Newton's method on a logarithm.

    The root of log P(a, e^u) = log q, or of log Q(a, e^u) = log q. In u = log x
    both sides are smooth and monotone, with slopes x f / P and -x f / Q. The
    search starts from the Wilson-Hilferty approximation with z, the normal
    quantile of P(a, x) (or, where that is not positive, from the lower-tail
    power law P = x^a / Gamma(a + 1); where z is +inf because P(a, x) = 1 - q
    rounds to 1, from x = a - log q, about where Q = q), brackets the root,
    bisects to within 1e-3 and then converges quadratically.
    """
    sign = 1 if lower else -1
    eps = mpmath.mpf(10) ** (-mpmath.mp.dps - 5)
    with mpmath.extradps(20):
        log_q = mpmath.log(q)

        def g(u: mpmath.mpf) -> mpmath.mpf:
            # Increasing in u for both branches after the sign.
            x = mpmath.exp(u)
            tail = _mp_gamma_cdf(a, x) if lower else _mp_gamma_sf(a, x)
            return sign * (mpmath.log(tail) - log_q)

        w = 1 - 1 / (9 * a) + z / (3 * mpmath.sqrt(a))
        if w == mpmath.inf:
            u0 = mpmath.log(a - log_q)
        elif w > 0:
            u0 = 3 * mpmath.log(w) + mpmath.log(a)
        else:
            u0 = (log_q + mpmath.loggamma(a + 1)) / a
        lo = hi = u0
        with mpmath.workdps(_BRACKET_DPS):
            step = mpmath.mpf(1) / 1000
            while g(lo) > 0:
                lo -= step
                step *= 2
            step = mpmath.mpf(1) / 1000
            while g(hi) < 0:
                hi += step
                step *= 2
            while hi - lo > mpmath.mpf(1) / 1000:
                mid = (lo + hi) / 2
                if g(mid) > 0:
                    hi = mid
                else:
                    lo = mid
        u = (lo + hi) / 2
        for _ in range(100):
            x = mpmath.exp(u)
            tail = _mp_gamma_cdf(a, x) if lower else _mp_gamma_sf(a, x)
            step = sign * (mpmath.log(tail) - log_q) / (x * _mp_gamma_pdf(a, x) / tail)
            u -= step
            if abs(step) <= eps:
                return mpmath.exp(u)
    raise ArithmeticError(f"gamma quantile ({a}, {q}, lower={lower}) did not converge")


_GAMMA_A_DESCRIPTION = "a in {0.01, 0.1, 0.5, 1, 1.5, 2, 3, 5, 10, 20, 50, 100, 1e3, 1e4, 1e5, 1e6}"

GAMMA_CDF = Spec(
    name="gamma_cdf",
    description=(
        "Gamma distribution cumulative distribution function P(a, x) (shape a, rate 1); "
        "chi-squared with df = 2a at 2x"
    ),
    inputs=("a", "x"),
    tolerance=5e-13,
    tolerance_reason=(
        "With rate 1 this is P(a, x), the function of the gammainc dataset, so it gets "
        "gammainc's tolerance (tightened from 1e-12 by the owner on 2026-12-11, "
        "docs/tolerance-proposal.md). The condition number "
        "|x f(x) / P| reaches 3.0e4 (a = 1e6, x = a - 30 sqrt(a)), so a method that rounds x / a "
        "loses up to 3.3e-12 there; one that forms x - a exactly (Sterbenz's lemma, "
        "a/2 <= x <= 2a) and expands in (x - a) / a, as Temme's uniform expansion does (DLMF "
        "8.12; Boost), loses only about k^2 2^-53 at x = a + k sqrt(a) (1e-13 at k = 30), so "
        "5e-13 demands such a method. SciPy's worst error here is 3.5e-13 (a = 1000, x = 500), "
        "except 2.1e-10 at a = 1e6, x = 990000 (P = 5.4e-24; the finite sum DLMF 8.4.10 "
        "confirms mpmath) and a subnormal result flushed to 0 at a = 50, x = 1e-5. Results "
        "below 2.2e-308 are judged relative to that number (conventions)"
    ),
    grid_description=(
        f"{_GAMMA_A_DESCRIPTION} x x in {{0, 1e-300, 1e-100, 1e-20, 1e-10, 1e-5, 1e-3, 0.01, "
        "0.1, 0.5, 1, 2, 5, 10, 20, 50, 100, 200, 500, 700, 750, 1e3, 1e4, 1e5, 1e6, 1e7, 1e10, "
        "1e300}, plus x = a + k sqrt(a) (rounded to a double) for k in {-30, -10, -3, -1, 1, 3, "
        "10, 30} where positive"
    ),
    grid=_gamma_x_grid,
    mpmath_fn=_mp_gamma_cdf,
    scipy_name="scipy.stats.gamma.cdf",
    scipy_fn=lambda a, x: st.gamma.cdf(x, a),
)

GAMMA_SF = Spec(
    name="gamma_sf",
    description=(
        "Gamma distribution survival function Q(a, x) = 1 - P(a, x) (shape a, rate 1); "
        "chi-squared with df = 2a at 2x"
    ),
    inputs=("a", "x"),
    tolerance=5e-13,
    tolerance_reason=(
        "Q = 1 - P, with gamma_cdf's tolerance for the same reasons: the condition number "
        "|x f(x) / Q| reaches 3.0e4 at a = 1e6, x = a + 30 sqrt(a), and is about x in the upper "
        "tail (up to about 745 at a normal result). SciPy's worst error here is 2.4e-13, "
        "except 7.4e-13 at a = 1000, x = a + 30 sqrt(a) (where a careful method loses about "
        "1e-13) and a subnormal result flushed to 0 at a = 5, x = 750"
    ),
    grid_description="the gamma_cdf grid",
    grid=_gamma_x_grid,
    mpmath_fn=_mp_gamma_sf,
    scipy_name="scipy.stats.gamma.sf",
    scipy_fn=lambda a, x: st.gamma.sf(x, a),
)

GAMMA_PPF = Spec(
    name="gamma_ppf",
    description=(
        "Gamma distribution quantile function, the x with P(a, x) = p (shape a, rate 1); "
        "half the chi-squared quantile with df = 2a"
    ),
    inputs=("a", "p"),
    tolerance=2e-13,
    tolerance_reason=(
        "p and a are exact doubles and 1 - p is exact for p >= 1/2, but in the lower tail the "
        "quantile is x = exp(L) with L = (log p + log Gamma(a + 1)) / a approximately; rounding L "
        "(or 1/a, which multiplies it) to a double changes x by |L| times 2^-53. The largest |L| "
        "at a nonzero, normal quantile on this grid is 691.3 (a = 0.01, p = 1e-3, x = 5.7e-301), "
        "so up to 7.7e-14 is unavoidable; 2e-13 allows 2.6x that and matches t_ppf. SciPy's "
        "worst error at the points it gets within tolerance is 1.1e-13 (a = 0.01, p = 0.01); it "
        "fails 6 points: 4.2e-12 to 4.7e-6 off at p = 5e-324 for a >= 100, and 4.7e-11 off at "
        "a = 1e6, p = 1e-10"
    ),
    grid_description=(
        f"{_GAMMA_A_DESCRIPTION} x p in {{0, 5e-324, 1e-300, 1e-100, 1e-50, 1e-20, 1e-10, "
        "1e-5, 1e-3, 0.01, 0.05, 0.1, 0.25, 0.4, 1/2 - 1e-10, 1/2, 1/2 + 1e-10, 0.6, 0.75, 0.9, "
        "0.95, 0.99, 0.999, and the doubles nearest 1 - 1e-5, 1 - 1e-10, 1 - 1e-15, 1}; the "
        "quantile is 0 at p = 0 (the end of the support) and p = 1 is tagged pole (+inf); for "
        "small a the lower-tail quantiles are below the smallest double"
    ),
    grid=_gamma_ppf_grid,
    mpmath_fn=_mp_gamma_ppf,
    scipy_name="scipy.stats.gamma.ppf",
    scipy_fn=lambda a, p: st.gamma.ppf(p, a),
    input_tags=_gamma_ppf_tags,
)

# --- gamma_isf and chi2_isf -------------------------------------------------------

# The upper-tail probabilities of the isf datasets. isf(q) exists because
# ppf(1 - q) loses a small q, so the grid goes down through the normal doubles
# (2^-1022 is the smallest) and the subnormal ones to 5e-324. The other half
# mirrors gamma_ppf's upper tail: there 1 - q is exact for a double q.
_ISF_Q = (0.0, 5e-324, 1e-315, 1e-310, 2.0**-1022, 1e-300, 1e-100, 1e-50, 1e-20, 1e-10, 1e-5,
          1e-3, 0.01, 0.05, 0.1, 0.5, 0.9, 0.99, 0.999, 1 - 1e-5, 1 - 1e-10, 1 - 1e-15,
          1.0)  # fmt: skip
_ISF_Q_DESCRIPTION = (
    "q in {0, the subnormal 5e-324, 1e-315 and 1e-310, 2^-1022 (the smallest normal double), "
    "1e-300, 1e-100, 1e-50, 1e-20, 1e-10, 1e-5, 1e-3, 0.01, 0.05, 0.1, 0.5, 0.9, 0.99, 0.999, "
    "and the doubles nearest 1 - 1e-5, 1 - 1e-10, 1 - 1e-15, 1}"
)
_CHI2_ISF_DF = (0.02, 0.1, 0.5, 1.0, 2.0, 3.0, 4.0, 5.0, 7.0, 10.0, 30.0, 100.0, 1e3, 1e4, 1e5)


def _gamma_isf_grid() -> list[tuple[float, float]]:
    return [(a, q) for a in _GAMMA_A for q in _ISF_Q]


def _chi2_isf_grid() -> list[tuple[float, float]]:
    return [(df, q) for df in _CHI2_ISF_DF for q in _ISF_Q]


def _unbounded_isf_tags(*args: float) -> list[str]:
    # The quantile is +inf at q = 0 (the last input). At q = 1 it is 0, the
    # end of the support: a finite value, so not a pole.
    return [POLE] if args[-1] == 0.0 else []


def _mp_gamma_isf(a: mpmath.mpf, q: mpmath.mpf) -> mpmath.mpf:
    """The x with Q(a, x) = q (0 < q <= 1): _mp_gamma_quantile on the upper
    tail for q <= 1/2, with q itself and never 1 - q, and on the lower tail
    P(a, x) = 1 - q (exact for a double q) above. isf(1) = 0."""
    if q == 1:
        return mpmath.mpf(0)
    upper = q <= mpmath.mpf(1) / 2
    with mpmath.extradps(20):
        # The normal quantile of P(a, x) = 1 - q; +inf where 1 - 2q rounds to 1.
        z = mpmath.sqrt(2) * mpmath.erfinv(1 - 2 * q)
    return _mp_gamma_quantile(a, q if upper else 1 - q, not upper, z)


def _mp_chi2_isf(df: mpmath.mpf, q: mpmath.mpf) -> mpmath.mpf:
    """Twice the gamma isf with shape df / 2."""
    return 2 * _mp_gamma_isf(df / 2, q)


GAMMA_ISF = Spec(
    name="gamma_isf",
    description=(
        "Gamma distribution inverse survival function, the x with Q(a, x) = q (shape a, rate 1)"
    ),
    inputs=("a", "q"),
    tolerance=2e-13,
    tolerance_reason=(
        "gamma_ppf's tolerance, by the same rule: a and q are exact doubles, but the value is "
        "x = exp(L) for small x, and rounding L to a double changes x by |L| times 2^-53. The "
        "largest |L| at a normal value on this grid is 691.3 (a = 0.01, q = 0.999, "
        "x = 5.7e-301), so up to 7.7e-14 is unavoidable; 2e-13 allows 2.6x that. The upper tail "
        "is better conditioned (x is about -log q). A subnormal q is an exact double too, and its "
        "logarithm is as accurate as any other: a plain double evaluation of log Q meets the "
        "tolerance at every one (tested). SciPy fails 22 points: 4.7e-13 to 1.6e-4 off at 20 of "
        "the 48 with a subnormal q, and 4.7e-11 and 1.7e-12 off at a = 1e6, q = 1 - 1e-10 and "
        "1 - 1e-15"
    ),
    grid_description=(
        f"{_GAMMA_A_DESCRIPTION} x {_ISF_Q_DESCRIPTION}; q = 0 is tagged pole (+inf) and the "
        "value is 0 at q = 1 (the end of the support); for small a the values for q near 1 are "
        "below the smallest double"
    ),
    grid=_gamma_isf_grid,
    mpmath_fn=_mp_gamma_isf,
    scipy_name="scipy.stats.gamma.isf",
    scipy_fn=lambda a, q: st.gamma.isf(q, a),
    input_tags=_unbounded_isf_tags,
)

CHI2_ISF = Spec(
    name="chi2_isf",
    description=("Chi-squared distribution inverse survival function, the x with Q(df/2, x/2) = q"),
    inputs=("df", "q"),
    tolerance=2e-13,
    tolerance_reason=(
        "Twice the gamma value with a = df/2, both exact in binary, so gamma_isf's tolerance and "
        "reason; the largest |log x| at a normal value here is 690.7 (df = 0.02, q = 0.999). "
        "SciPy fails 17 points, all with a subnormal q (4.7e-13 to 1.6e-4 off)"
    ),
    grid_description=(
        "df in {0.02, 0.1, 0.5, 1, 2, 3, 4, 5, 7, 10, 30, 100, 1e3, 1e4, 1e5} x "
        f"{_ISF_Q_DESCRIPTION}; q = 0 is tagged pole (+inf) and the value is 0 at q = 1"
    ),
    grid=_chi2_isf_grid,
    mpmath_fn=_mp_chi2_isf,
    scipy_name="scipy.stats.chi2.isf",
    scipy_fn=lambda df, q: st.chi2.isf(q, df),
    input_tags=_unbounded_isf_tags,
)

# --- t_isf ------------------------------------------------------------------------


def _t_isf_grid() -> list[tuple[float, float]]:
    # The isf probabilities and the two next to 1/2, where the quantile is near 0.
    qs = sorted({*_ISF_Q, 0.5 - 1e-10, 0.5 + 1e-10})
    return [(df, q) for df in _T_DF for q in qs]


def _mp_t_isf(df: mpmath.mpf, q: mpmath.mpf) -> mpmath.mpf:
    """The x with 1 - F(x) = q: by symmetry -ppf(q), so 1 - q is never formed."""
    return -_mp_t_ppf(df, q)


T_ISF = Spec(
    name="t_isf",
    description="Student's t inverse survival function, the x with 1 - F(x; df) = q",
    inputs=("df", "q"),
    tolerance=2e-13,
    tolerance_reason=(
        "isf(q) = -ppf(q), so t_ppf's rule applies: the value is x = exp(L) in the tail and "
        "rounding L to a double changes x by |L| times 2^-53. The largest |L| at a normal value "
        "on this grid is 707.3 (df = 1, q = 2^-1022, x = 1.4e307), so up to 7.9e-14 is "
        "unavoidable; 2e-13 allows 2.5x that. A subnormal q is an exact double too, and its "
        "logarithm is as accurate as any other. SciPy fails 65 points: -inf (the wrong sign) for "
        "tiny q at df from 2.5 to 100, values capped near 1e153 for df <= 1.5, up to 1.3% off at "
        "subnormal q for df >= 50, and next to q = 1/2 for df <= 20 (0 for df = 4)"
    ),
    grid_description=(
        f"{_T_DF_DESCRIPTION} x {_ISF_Q_DESCRIPTION} and 1/2 +- 1e-10; q = 0 and q = 1 are "
        "tagged pole (+inf and -inf); values beyond the largest double (df <= 1 with a tiny q) "
        "are tagged overflow"
    ),
    grid=_t_isf_grid,
    mpmath_fn=_mp_t_isf,
    scipy_name="scipy.stats.t.isf",
    scipy_fn=lambda df, q: st.t.isf(q, df),
    input_tags=_t_ppf_tags,
)

# --- gamma_pdf and chi2_pdf -------------------------------------------------------

# Shapes: below 1 (infinite at 0), whole and fractional ones up to 160 (where a
# method may still use Gamma(a) itself), the edge where Gamma(a) overflows
# (171.6), and large ones.
_GAMMA_PDF_A = (0.01, 0.1, 0.5, 0.9, 1.0, 1.5, 2.0, 2.5, 3.0, 5.0, 7.5, 10.0, 20.0, 50.0,
                100.0, 143.0, 144.0, 150.0, 160.0, 161.0, 171.5, 200.0, 1e3, 1e4, 1e5, 1e6,
                1e8, 1e10, 1e15)  # fmt: skip
_GAMMA_PDF_X = (0.0, 5e-324, 1e-310, 1e-300, 1e-100, 1e-20, 1e-10, 1e-5, 1e-3, 0.01, 0.1,
                0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0, 200.0, 500.0, 700.0, 750.0, 1e3,
                1500.0, 1e4, 1e5, 1e6, 1e10, 1e100, 1e300, _T_MAX)  # fmt: skip
_GAMMA_PDF_K = (-30, -10, -5, -3, -1, 0, 1, 3, 5, 10, 30)
_CHI2_PDF_DF = (0.01, 0.1, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 7.0, 10.0, 20.0, 50.0, 100.0,
                200.0, 288.0, 300.0, 320.0, 321.0, 500.0, 1e3, 1e4, 1e5, 1e6, 1e10,
                1e15)  # fmt: skip


def _gamma_pdf_grid() -> list[tuple[float, float]]:
    # x across the whole axis and a + k sqrt(a) (rounded to doubles).
    points = set(itertools.product(_GAMMA_PDF_A, _GAMMA_PDF_X))
    for a in _GAMMA_PDF_A:
        points.update((a, x) for k in _GAMMA_PDF_K if (x := a + k * math.sqrt(a)) > 0)
    return sorted(points)


def _chi2_pdf_grid() -> list[tuple[float, float]]:
    # The same x and df + k sqrt(2 df), the mean plus k standard deviations.
    points = set(itertools.product(_CHI2_PDF_DF, _GAMMA_PDF_X))
    for df in _CHI2_PDF_DF:
        points.update((df, x) for k in _GAMMA_PDF_K if (x := df + k * math.sqrt(2 * df)) > 0)
    return sorted(points)


def _gamma_pdf_tags(a: float, x: float) -> list[str]:
    # The density is infinite at x = 0 for shapes below 1.
    return [POLE] if x == 0 and a < 1 else []


def _chi2_pdf_tags(df: float, x: float) -> list[str]:
    return _gamma_pdf_tags(df / 2, x)


def gamma_logpdf(a: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    """log f(x; a) = (a - 1) log x - x - log Gamma(a) for x > 0 (A&S 26.1.32).

    The terms reach 3.4e16 (a = 1e15) near the mean and cancel to about -18;
    100 extra bits keep far more than the working precision.
    """
    with mpmath.extraprec(100):
        return (a - 1) * mpmath.log(x) - x - mpmath.loggamma(a)


def _mp_gamma_density(a: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    if x == 0:
        # a < 1 is a pole; otherwise x^(a - 1) is 1 (a = 1) or 0.
        return mpmath.mpf(1 if a == 1 else 0)
    with mpmath.extraprec(100):
        return mpmath.exp(gamma_logpdf(a, x))


def _mp_chi2_density(df: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    """X is chi-squared(df) exactly when X / 2 is gamma(df / 2, rate 1)."""
    return _mp_gamma_density(df / 2, x / 2) / 2


_GAMMA_PDF_X_DESCRIPTION = (
    "x in {0, 5e-324, 1e-310, 1e-300, 1e-100, 1e-20, 1e-10, 1e-5, 1e-3, 0.01, 0.1, 0.5, 1, 2, "
    "5, 10, 20, 50, 100, 200, 500, 700, 750, 1e3, 1500, 1e4, 1e5, 1e6, 1e10, 1e100, 1e300, the "
    "largest double}"
)

GAMMA_PDF = Spec(
    name="gamma_pdf",
    description="Gamma distribution density x^(a - 1) e^-x / Gamma(a) (shape a, rate 1)",
    inputs=("a", "x"),
    tolerance=2e-13,
    tolerance_reason=(
        "a and x are exact. For a > 1 the density is the Poisson probability of k = a - 1 at "
        "rate x, so the reasoning of poisson_pmf applies: Loader's saddle-point form gives "
        "log f to within a few ulps of itself, and exponentiating it costs about |log f| "
        "2^-53, at most 7.9e-14 at a normal result (|log f| <= 709.8; tested); the direct "
        "product is as good where nothing overflows. 2e-13 as for poisson_pmf. The naive sum "
        "(a - 1) log(x) - x - log Gamma(a) loses about its largest term times 2^-53. Results "
        "below 2.2e-308 are judged relative to that number (conventions)"
    ),
    grid_description=(
        "a in {0.01, 0.1, 0.5, 0.9, 1, 1.5, 2, 2.5, 3, 5, 7.5, 10, 20, 50, 100, 143, 144, 150, "
        f"160, 161, 171.5, 200, 1e3, 1e4, 1e5, 1e6, 1e8, 1e10, 1e15}} x {_GAMMA_PDF_X_DESCRIPTION}, "
        "plus x = a + k sqrt(a) (rounded to a double) for k in {-30, -10, -5, -3, -1, 0, 1, 3, 5, "
        "10, 30} where positive; x = 0 with a < 1 is tagged pole (infinite density)"
    ),
    grid=_gamma_pdf_grid,
    mpmath_fn=_mp_gamma_density,
    scipy_name="scipy.stats.gamma.pdf",
    scipy_fn=lambda a, x: st.gamma.pdf(x, a),
    input_tags=_gamma_pdf_tags,
)

CHI2_PDF = Spec(
    name="chi2_pdf",
    description=(
        "Chi-squared density x^(df/2 - 1) e^(-x/2) / (2^(df/2) Gamma(df/2)) (df degrees of freedom)"
    ),
    inputs=("df", "x"),
    tolerance=2e-13,
    tolerance_reason=(
        "Half the gamma density of shape df / 2 at x / 2, both exact halvings, so gamma_pdf's "
        "tolerance for the same reasons (|log f| <= 709.8 at a normal result; tested)"
    ),
    grid_description=(
        "df in {0.01, 0.1, 0.5, 1, 1.5, 2, 3, 4, 5, 7, 10, 20, 50, 100, 200, 288, 300, 320, 321, "
        f"500, 1e3, 1e4, 1e5, 1e6, 1e10, 1e15}} x {_GAMMA_PDF_X_DESCRIPTION}, plus x = df + k sqrt(2 df) "
        "(rounded to a double) for k in {-30, -10, -5, -3, -1, 0, 1, 3, 5, 10, 30} where "
        "positive; x = 0 with df < 2 is tagged pole (infinite density)"
    ),
    grid=_chi2_pdf_grid,
    mpmath_fn=_mp_chi2_density,
    scipy_name="scipy.stats.chi2.pdf",
    scipy_fn=lambda df, x: st.chi2.pdf(x, df),
    input_tags=_chi2_pdf_tags,
)


# --- inverse gamma distribution (shape a, rate 1) -----------------------------

# X is inverse gamma with shape a and rate 1 exactly when T = 1 / X is gamma
# with shape a and rate 1, so F(x) = Q(a, 1/x), 1 - F(x) = P(a, 1/x) and the
# quantile is 1 / (the gamma quantile at 1 - p). Shapes up to 1e4: see the
# tolerance reason. a = 150 was added after an off-grid scan: from about
# a = 108 to 171, x^(-a-1) overflows a double at the bulk's x while Gamma(a)
# does not, so a density formed as x^(-a-1) e^(-1/x) / Gamma(a) is inf or NaN.
_INVGAMMA_A = tuple(sorted({a for a in _GAMMA_A if a <= 1e4} | {150.0}))


def _invgamma_x_grid() -> list[tuple[float, float]]:
    # The reciprocals (rounded to doubles) of the gamma_cdf grid's t, so that
    # 1/x visits the same places, plus 0 and two x where 1/x overflows a double.
    points = set()
    for a in _INVGAMMA_A:
        ts = [t for t in _GAMMA_X if t > 0]
        ts += [t for k in _GAMMA_K if (t := a + k * math.sqrt(a)) > 0]
        points.update((a, 1 / t) for t in ts)
        points.update((a, x) for x in (0.0, 5e-324, 1e-310))
    return sorted(points)


def _mp_reciprocal(x: mpmath.mpf) -> mpmath.mpf:
    # 1/x with 60 extra bits, so rounding it costs nothing at the working precision.
    with mpmath.extraprec(60):
        return 1 / x


def _mp_invgamma_cdf(a: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    """F(x) = Q(a, 1/x) (shape a, rate 1), 0 for x <= 0."""
    return _mp_gamma_sf(a, _mp_reciprocal(x)) if x > 0 else mpmath.mpf(0)


def _mp_invgamma_sf(a: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    """1 - F(x) = P(a, 1/x) (shape a, rate 1), 1 for x <= 0."""
    return _mp_gamma_cdf(a, _mp_reciprocal(x)) if x > 0 else mpmath.mpf(1)


def invgamma_cdf_condition(a: float, x: float) -> mpmath.mpf:
    """|x f(x) / F(x)|, which equals gamma_sf_condition at t = 1/x: F(x) = Q(a, 1/x)
    and d log F / d log x = -d log Q / d log t."""
    return gamma_sf_condition(a, _mp_reciprocal(mpmath.mpf(x)))


def invgamma_sf_condition(a: float, x: float) -> mpmath.mpf:
    """|x f(x) / (1 - F(x))| = gamma_cdf_condition at t = 1/x."""
    return gamma_cdf_condition(a, _mp_reciprocal(mpmath.mpf(x)))


def _invgamma_ppf_grid() -> list[tuple[float, float]]:
    ps = sorted({p for _, p in _gamma_ppf_grid()})
    return [(a, p) for a in _INVGAMMA_A for p in ps]


def _mp_invgamma_ppf(a: mpmath.mpf, p: mpmath.mpf) -> mpmath.mpf:
    """The x with F(x) = Q(a, 1/x) = p (0 <= p < 1): x = 1/t, with t the gamma
    quantile on the upper tail Q(a, t) = p for p <= 1/2 and on the lower tail
    P(a, t) = 1 - p above (1 - p exact). ppf(0) = 0, the end of the support."""
    if p == 0:
        return mpmath.mpf(0)
    return _mp_reciprocal(_mp_gamma_isf(a, p))


_INVGAMMA_A_DESCRIPTION = "a in {0.01, 0.1, 0.5, 1, 1.5, 2, 3, 5, 10, 20, 50, 100, 150, 1e3, 1e4}"
_INVGAMMA_TOLERANCE_REASON = (
    "F(x) = Q(a, 1/x) and 1 - F(x) = P(a, 1/x), the functions of gamma_sf and gamma_cdf, so "
    "they get gamma's tolerance, 5e-13 (tightened from 1e-12 by the owner on 2026-12-11, "
    "docs/tolerance-proposal.md), and the condition number |x f(x) / F(x)| is gamma's at "
    "t = 1/x. Unlike gamma's x, t = 1/x is not an exact double: rounding it (as SciPy, Boost "
    "and statrs all do) costs the condition number times 2^-53. Shapes stop at 1e4, where the "
    "largest condition number at a normal result is 3.0e3 (t = a -+ 30 sqrt(a)) and rounding "
    "costs at most 3.4e-13, so with a careful method's own error (about 1e-13 there, as for "
    "gamma_cdf) it stays inside 5e-13; the patched puruspe in fixes/puruspe, given the rounded "
    "1/x, is within 2.9e-13 here. At gamma's a = 1e5 and 1e6 rounding would cost 1.1e-12 and "
    "3.3e-12, beyond the tolerance, so a correct method that rounds 1/x would fail there. "
    "Results below 2.2e-308 are judged relative to that number (conventions). SciPy's worst "
    "error here is 3.6e-13, except 7.5e-13 at cdf a = 1e3, x = 1/(a + 30 sqrt(a)) (the point "
    "where gamma_sf's SciPy error is 7.4e-13) and one subnormal result flushed to 0 in each "
    "function (cdf at a = 5, x = 1/750; sf at a = 50, x = 1/1e-5)"
)
_INVGAMMA_X_DESCRIPTION = (
    f"{_INVGAMMA_A_DESCRIPTION} x x = 1/t (rounded to a double) for t in {{1e-300, 1e-100, "
    "1e-20, 1e-10, 1e-5, 1e-3, 0.01, 0.1, 0.5, 1, 2, 5, 10, 20, 50, 100, 200, 500, 700, 750, "
    "1e3, 1e4, 1e5, 1e6, 1e7, 1e10, 1e300} and t = a + k sqrt(a) (rounded to a double first) "
    "for k in {-30, -10, -3, -1, 1, 3, 10, 30} where positive, plus x = 0, 5e-324 and 1e-310 "
    "(where 1/x overflows a double)"
)

INVGAMMA_CDF = Spec(
    name="invgamma_cdf",
    description=(
        "Inverse gamma distribution cumulative distribution function Q(a, 1/x) (shape a, rate 1)"
    ),
    inputs=("a", "x"),
    tolerance=5e-13,
    tolerance_reason=_INVGAMMA_TOLERANCE_REASON,
    grid_description=_INVGAMMA_X_DESCRIPTION,
    grid=_invgamma_x_grid,
    mpmath_fn=_mp_invgamma_cdf,
    scipy_name="scipy.stats.invgamma.cdf",
    scipy_fn=lambda a, x: st.invgamma.cdf(x, a),
)

INVGAMMA_SF = Spec(
    name="invgamma_sf",
    description=(
        "Inverse gamma distribution survival function P(a, 1/x) = 1 - F(x) (shape a, rate 1)"
    ),
    inputs=("a", "x"),
    tolerance=5e-13,
    tolerance_reason=_INVGAMMA_TOLERANCE_REASON,
    grid_description=f"the invgamma_cdf grid: {_INVGAMMA_X_DESCRIPTION}",
    grid=_invgamma_x_grid,
    mpmath_fn=_mp_invgamma_sf,
    scipy_name="scipy.stats.invgamma.sf",
    scipy_fn=lambda a, x: st.invgamma.sf(x, a),
)

INVGAMMA_PPF = Spec(
    name="invgamma_ppf",
    description=(
        "Inverse gamma distribution quantile function, the x with Q(a, 1/x) = p "
        "(shape a, rate 1); the reciprocal of the gamma quantile at 1 - p"
    ),
    inputs=("a", "p"),
    tolerance=2e-13,
    tolerance_reason=(
        "As for gamma_ppf: the quantile is x = 1/t with t = exp(L), and rounding L (or 1/a, which "
        "multiplies it in the gamma lower tail) to a double changes x by |log x| times 2^-53. "
        "The largest |log x| at a finite, normal quantile on this grid is 691.3 (a = 0.01, "
        "p = 0.999, x = 1.8e300), so up to 7.7e-14 is unavoidable; 2e-13 allows 2.6x that "
        "and matches gamma_ppf. Quantiles above the largest double are tagged overflow. SciPy "
        "fails 11 of the 15 points with p = 5e-324 (5.5e-13 to 1.6e-4 off; it is right at "
        "a = 1, 1.5, 2 and 3) and no other point"
    ),
    grid_description=(
        f"{_INVGAMMA_A_DESCRIPTION} x the gamma_ppf probabilities p in {{0, 5e-324, 1e-300, "
        "1e-100, 1e-50, 1e-20, 1e-10, 1e-5, 1e-3, 0.01, 0.05, 0.1, 0.25, 0.4, 1/2 - 1e-10, 1/2, "
        "1/2 + 1e-10, 0.6, 0.75, 0.9, 0.95, 0.99, 0.999, and the doubles nearest 1 - 1e-5, "
        "1 - 1e-10, 1 - 1e-15, 1}; the quantile is 0 at p = 0 (the end of the support) and "
        "p = 1 is tagged pole (+inf); for small a the upper quantiles are above the largest "
        "double"
    ),
    grid=_invgamma_ppf_grid,
    mpmath_fn=_mp_invgamma_ppf,
    scipy_name="scipy.stats.invgamma.ppf",
    scipy_fn=lambda a, p: st.invgamma.ppf(p, a),
    input_tags=_gamma_ppf_tags,
)

# --- chi distribution (k degrees of freedom) -----------------------------------

# X is chi with k degrees of freedom exactly when X^2 / 2 is gamma with shape
# k/2 and rate 1, so F(x) = P(k/2, x^2/2), 1 - F(x) = Q(k/2, x^2/2) and the
# quantile is sqrt(2 t) with t the gamma quantile. k is an integer (statrs
# takes a u64). 160 and 161 straddle statrs's switch from the direct density
# to exp(ln_pdf); k stops at 1e4 (shape 5e3): see the tolerance reason.
_CHI_K = (1.0, 2.0, 3.0, 5.0, 10.0, 20.0, 50.0, 100.0, 160.0, 161.0, 300.0, 1e3, 1e4)
# x where x * x / 2 underflows to 0 (5e-324, 1e-170), to one of the five
# smallest subnormals (4e-162: 1e-323) or to a subnormal (1e-160), or where
# x * x overflows (1e155, 1e300).
_CHI_X_EXTRA = (0.0, 5e-324, 1e-170, 4e-162, 1e-160, 1e155, 1e300)


def _chi_x_grid() -> list[tuple[float, float]]:
    # x = sqrt(2 t) (rounded to a double) for the gamma_cdf grid's t at shape
    # k/2, so that x^2/2 visits the same places, plus the extra x.
    points = set()
    for k in _CHI_K:
        a = k / 2
        ts = [t for t in _GAMMA_X if t > 0]
        ts += [t for j in _GAMMA_K if (t := a + j * math.sqrt(a)) > 0]
        points.update((k, math.sqrt(2 * t)) for t in ts)
        points.update((k, x) for x in _CHI_X_EXTRA)
    return sorted(points)


def _mp_half_square(x: mpmath.mpf) -> mpmath.mpf:
    # x^2 / 2 with 60 extra bits, so rounding it costs nothing at the working precision.
    with mpmath.extraprec(60):
        return x * x / 2


def _mp_chi_cdf(k: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    """F(x) = P(k/2, x^2/2), 0 for x <= 0."""
    return _mp_gamma_cdf(k / 2, _mp_half_square(x)) if x > 0 else mpmath.mpf(0)


def _mp_chi_sf(k: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    """1 - F(x) = Q(k/2, x^2/2), 1 for x <= 0."""
    return _mp_gamma_sf(k / 2, _mp_half_square(x)) if x > 0 else mpmath.mpf(1)


def chi_cdf_condition(k: float, x: float) -> mpmath.mpf:
    """|x f(x) / F(x)| = 2 gamma_cdf_condition(k/2, x^2/2): F(x) = P(k/2, t) with
    t = x^2/2, and d log t / d log x = 2."""
    return 2 * gamma_cdf_condition(k / 2, _mp_half_square(mpmath.mpf(x)))


def chi_sf_condition(k: float, x: float) -> mpmath.mpf:
    """|x f(x) / (1 - F(x))| = 2 gamma_sf_condition(k/2, x^2/2)."""
    return 2 * gamma_sf_condition(k / 2, _mp_half_square(mpmath.mpf(x)))


def _chi_ppf_grid() -> list[tuple[float, float]]:
    ps = sorted({p for _, p in _gamma_ppf_grid()})
    return [(k, p) for k in _CHI_K for p in ps]


def _mp_chi_ppf(k: mpmath.mpf, p: mpmath.mpf) -> mpmath.mpf:
    """The x with P(k/2, x^2/2) = p (0 <= p < 1): sqrt(2 t), t the gamma quantile."""
    t = _mp_gamma_ppf(k / 2, p)
    with mpmath.extraprec(60):
        return mpmath.sqrt(2 * t)


_CHI_K_DESCRIPTION = "k in {1, 2, 3, 5, 10, 20, 50, 100, 160, 161, 300, 1e3, 1e4}"
_CHI_TOLERANCE_REASON = (
    "F(x) = P(k/2, x^2/2) and 1 - F(x) = Q(k/2, x^2/2), the functions of gamma_cdf and "
    "gamma_sf, so they get gamma's tolerance, 5e-13 (tightened from 1e-12 by the owner on "
    "2026-12-11, docs/tolerance-proposal.md). The condition number |x f(x) / F(x)| is "
    "twice gamma's at t = x^2/2, but t is not an exact double: rounding x * x (as SciPy and "
    "statrs do; halving is exact) costs gamma's condition number at t times 2^-53. Degrees of "
    "freedom stop at 1e4 (shape 5e3), where gamma's largest condition number at a normal result "
    "is 2.1e3 (t = a -+ 30 sqrt(a)) and rounding costs at most 2.4e-13, so with a careful "
    "method's own error (about 1e-13 there) it stays inside 5e-13; the patched puruspe in "
    "fixes/puruspe, given the rounded x * x / 2, is within 1.4e-13 wherever x * x does not "
    "underflow. At k = 2e6 (gamma's a = 1e6) rounding would cost 3.3e-12, beyond the "
    "tolerance. Results below 2.2e-308 are judged "
    "relative to that number (conventions). SciPy's worst error at the other points is 3.0e-13 "
    "(sf, k = 1000, x = sqrt(2 (a + 3 sqrt(a)))); it is 1.3e-12 and 5.1e-12 off at k = 1e4 "
    "(cdf at x = 75.88, sf at x = 119.34, where the finite sum DLMF 8.4.10 confirms mpmath), "
    "flushes 1 cdf and 3 sf subnormal results to 0, and for k = 1 loses digits where x * x "
    "is subnormal (x = 4e-162 and 1e-160) and returns 0 where it underflows (x = 1e-170)"
)
_CHI_X_DESCRIPTION = (
    f"{_CHI_K_DESCRIPTION} x x = sqrt(2 t) (rounded to a double) for t in {{1e-300, 1e-100, "
    "1e-20, 1e-10, 1e-5, 1e-3, 0.01, 0.1, 0.5, 1, 2, 5, 10, 20, 50, 100, 200, 500, 700, 750, "
    "1e3, 1e4, 1e5, 1e6, 1e7, 1e10, 1e300} and t = a + j sqrt(a) with a = k/2 (rounded to a "
    "double first) for j in {-30, -10, -3, -1, 1, 3, 10, 30} where positive, plus x = 0, "
    "5e-324, 1e-170, 4e-162 and 1e-160 (where x * x / 2 underflows to 0, 1e-323 or a "
    "subnormal), 1e155 and 1e300 (where x * x overflows)"
)

CHI_CDF = Spec(
    name="chi_cdf",
    description=(
        "Chi distribution cumulative distribution function P(k/2, x^2/2) (k degrees of freedom)"
    ),
    inputs=("k", "x"),
    tolerance=5e-13,
    tolerance_reason=_CHI_TOLERANCE_REASON,
    grid_description=_CHI_X_DESCRIPTION,
    grid=_chi_x_grid,
    mpmath_fn=_mp_chi_cdf,
    scipy_name="scipy.stats.chi.cdf",
    scipy_fn=lambda k, x: st.chi.cdf(x, k),
)

CHI_SF = Spec(
    name="chi_sf",
    description=(
        "Chi distribution survival function Q(k/2, x^2/2) = 1 - F(x) (k degrees of freedom)"
    ),
    inputs=("k", "x"),
    tolerance=5e-13,
    tolerance_reason=_CHI_TOLERANCE_REASON,
    grid_description=f"the chi_cdf grid: {_CHI_X_DESCRIPTION}",
    grid=_chi_x_grid,
    mpmath_fn=_mp_chi_sf,
    scipy_name="scipy.stats.chi.sf",
    scipy_fn=lambda k, x: st.chi.sf(x, k),
)

CHI_PPF = Spec(
    name="chi_ppf",
    description=(
        "Chi distribution quantile function, the x with P(k/2, x^2/2) = p (k degrees of "
        "freedom); sqrt(2 t) with t the gamma quantile"
    ),
    inputs=("k", "p"),
    tolerance=2e-13,
    tolerance_reason=(
        "As for gamma_ppf: the quantile is x = sqrt(2 t) with t = exp(L), and rounding L (or 2/k, "
        "which multiplies it in the lower tail) to a double changes t by |L| times 2^-53 and x by "
        "half that. The largest |L| / 2 = |log(x / sqrt(2))| at a nonzero, normal quantile on "
        "this grid is 690.9 (k = 1, p = 1e-300, x = 1.25e-300), so up to 7.7e-14 is "
        "unavoidable; 2e-13 allows 2.6x that and matches gamma_ppf. Subnormal quantiles are "
        "judged relative to 2.2e-308 (conventions). SciPy's worst error at the points it gets "
        "within tolerance is 1.8e-14 (k = 3, p = 1e-300); it fails 4: 0 instead of 1.25e-300 "
        "at k = 1, p = 1e-300, and 1.2e-9 to 1.6e-8 off at p = 5e-324 for k >= 300"
    ),
    grid_description=(
        f"{_CHI_K_DESCRIPTION} x the gamma_ppf probabilities p in {{0, 5e-324, 1e-300, 1e-100, "
        "1e-50, 1e-20, 1e-10, 1e-5, 1e-3, 0.01, 0.05, 0.1, 0.25, 0.4, 1/2 - 1e-10, 1/2, "
        "1/2 + 1e-10, 0.6, 0.75, 0.9, 0.95, 0.99, 0.999, and the doubles nearest 1 - 1e-5, "
        "1 - 1e-10, 1 - 1e-15, 1}; the quantile is 0 at p = 0 (the end of the support) and "
        "p = 1 is tagged pole (+inf)"
    ),
    grid=_chi_ppf_grid,
    mpmath_fn=_mp_chi_ppf,
    scipy_name="scipy.stats.chi.ppf",
    scipy_fn=lambda k, p: st.chi.ppf(p, k),
    input_tags=_gamma_ppf_tags,
)

# --- exponential distribution ---------------------------------------------------


def _expon_x_grid() -> list[tuple[float]]:
    # Tiny x (where 1 - e^-x cancels), x = 0..40 step 0.25 (exact; the cdf
    # rounds to 1 from about 37.4), the edge where e^-x becomes subnormal
    # (708.40) and 0 (745.13), decades for huge x, and negative x.
    small = [float(f"1e-{k}") for k in range(1, 21)] + [5e-324, 1e-310]
    dense = [i / 4 for i in range(161)]
    edge = [50.0, 100.0, 200.0, 500.0, 700.0, 705.0, 708.0, 708.25, 708.5, 709.0, 709.75,
            710.0, 720.0, 730.0, 740.0, 744.0, 745.0, 745.125, 745.25, 746.0, 750.0, 1000.0]  # fmt: skip
    decades = _decades()
    negative = [-0.25, -1.0, *(-d for d in decades)]
    return [(x,) for x in sorted(set(small + dense + edge + decades + negative))]


def _mp_expon_cdf(x: mpmath.mpf) -> mpmath.mpf:
    # F(x) = 1 - e^-x = -expm1(-x) for x >= 0 (rate 1), 0 below the support.
    # mpmath.expm1 keeps full relative precision for tiny x.
    return -mpmath.expm1(-x) if x > 0 else mpmath.mpf(0)


def _mp_expon_sf(x: mpmath.mpf) -> mpmath.mpf:
    return mpmath.exp(-x) if x > 0 else mpmath.mpf(1)


def expon_cdf_condition(x: float) -> mpmath.mpf:
    """|x f(x) / F(x)| = x / (e^x - 1): at most 1 (its limit at x = 0)."""
    x = mpmath.mpf(x)
    return x / mpmath.expm1(x)


def expon_sf_condition(x: float) -> mpmath.mpf:
    """|x f(x) / Q(x)| = x."""
    return abs(mpmath.mpf(x))


def _expon_ppf_tags(p: float) -> list[str]:
    # The quantile is +inf at p = 1. At p = 0 it is 0, the end of the support:
    # a finite value, so not a pole.
    return [POLE] if p == 1.0 else []


def _mp_expon_ppf(p: mpmath.mpf) -> mpmath.mpf:
    # x = -log(1 - p) = -log1p(-p); -p is exact, and mpmath.log1p keeps full
    # relative precision for tiny p.
    return -mpmath.log1p(-p)


_EXPON_X_DESCRIPTION = (
    "x = 10^-k for k = 1..20, 5e-324, 1e-310, x = 0..40 step 0.25, 50, 100, 200, 500, 700, "
    "705, 708, 708.25, 708.5, 709, 709.75, 710, 720, 730, 740, 744, 745, 745.125, 745.25, 746, "
    "750, 1000, +-10^k for k = -300..300 step 10, -0.25 and -1"
)

EXPON_CDF = Spec(
    name="expon_cdf",
    description=(
        "Exponential distribution cumulative distribution function 1 - e^-x (rate 1); "
        "the gamma distribution with shape 1"
    ),
    inputs=("x",),
    tolerance=1e-13,
    tolerance_reason=(
        "x is an exact double and -expm1(-x) of an exact argument is within an ulp or so in "
        "any good libm, so nothing beyond a few ulps is unavoidable. The condition number "
        "|x f(x) / F(x)| = x / (e^x - 1) is at most 1, so even a method that rounds a "
        "quantity proportional to x (rate times x for another rate) loses at most 2^-53. "
        "1e-13 as for the other functions; SciPy's worst error here is 2.2e-16 (one subnormal step "
        "at x = 5e-324 and 1e-310, judged relative to 2.2e-308)"
    ),
    grid_description=(
        f"{_EXPON_X_DESCRIPTION}; F is 0 for x <= 0 and rounds to 1 above about 37.4"
    ),
    grid=_expon_x_grid,
    mpmath_fn=_mp_expon_cdf,
    scipy_name="scipy.stats.expon.cdf",
    scipy_fn=st.expon.cdf,
)

EXPON_SF = Spec(
    name="expon_sf",
    description="Exponential distribution survival function e^-x (rate 1)",
    inputs=("x",),
    tolerance=1e-13,
    tolerance_reason=(
        "x is an exact double and exp(-x) of an exact argument is within an ulp or so in any "
        "good libm. The condition number |x f(x) / Q(x)| = x reaches 708.4 at the last normal "
        "result, so a method that rounds a quantity proportional to x (rate times x for "
        "another rate, not checked here) would lose up to 7.9e-14 there; with rate 1 nothing "
        "is rounded. 1e-13 as for the other functions; SciPy's worst error here is 2.1e-16. "
        "Results below 2.2e-308 are judged relative to that number (conventions)"
    ),
    grid_description=(
        f"the expon_cdf grid: {_EXPON_X_DESCRIPTION}; Q is 1 for x <= 0, subnormal from "
        "about x = 708.40 and 0 above about 745.13"
    ),
    grid=_expon_x_grid,
    mpmath_fn=_mp_expon_sf,
    scipy_name="scipy.stats.expon.sf",
    scipy_fn=st.expon.sf,
)

EXPON_PPF = Spec(
    name="expon_ppf",
    description="Exponential distribution quantile function -log(1 - p) (rate 1)",
    inputs=("p",),
    tolerance=1e-13,
    tolerance_reason=(
        "p is an exact double, so -p is exact and -log1p(-p) is within an ulp or so in any "
        "good libm (log(1 - p) also, for p >= 1/2, where 1 - p is exact); nothing beyond a "
        "few ulps is unavoidable. 1e-13 as for the other functions; SciPy's worst error here "
        "is 1.6e-16"
    ),
    grid_description=(
        "the norm_ppf grid: p = 10^-k for k = 1..20 and 30..300 step 10, the doubles nearest "
        "1 - 10^-k for k = 1..16, i/64 for i = 0..64, 1/2 +- 10^-k for k = 5, 10, 15, and "
        "5e-324, 1e-310, 2^-1022; the quantile is 0 at p = 0 (the end of the support) and "
        "p = 1 is tagged pole (+inf)"
    ),
    grid=_norm_ppf_grid,
    mpmath_fn=_mp_expon_ppf,
    scipy_name="scipy.stats.expon.ppf",
    scipy_fn=st.expon.ppf,
    input_tags=_expon_ppf_tags,
)

# --- Weibull distribution (shape k, scale lambda) ------------------------------

# F(x) = 1 - exp(-(x/lambda)^k) for x >= 0. Scales are powers of two, so
# x/lambda is exact for every grid x (each is u * lambda with u and the
# product normal doubles): only t = (x/lambda)^k needs rounding. Scales
# 2^-500 and 2^500 make lambda^-k overflow or underflow (to 0 or a
# subnormal) for shapes from 2 up, which a method that computes x^k and
# lambda^-k apart cannot survive.
_WEIBULL_SHAPES = (0.1, 0.5, 1.0, 1.5, 2.0, 2.1, 3.5, 10.0, 100.0)
_WEIBULL_SCALE_EXPONENTS = (-500, -10, 0, 10, 500)
# Targets for t = (x/lambda)^k: both tails, the bulk, where the cdf rounds to
# 1 (37), where the sf becomes subnormal (708.4) and 0 (745.13), and beyond.
_WEIBULL_T = (1e-300, 1e-100, 1e-20, 1e-10, 1e-5, 1e-3, 0.1, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0,
              37.0, 50.0, 100.0, 300.0, 700.0, 708.5, 740.0, 745.5, 1e3, 1e10, 1e300)  # fmt: skip


def _weibull_x_grid() -> list[tuple[float, float, float]]:
    # x = u lambda with u the double nearest t^(1/k); kept where u and x are
    # normal and finite (then x/lambda = u exactly). Plus x = 0 and x = -lambda.
    points = set()
    for k in _WEIBULL_SHAPES:
        for m in _WEIBULL_SCALE_EXPONENTS:
            scale = math.ldexp(1.0, m)
            points.update({(k, scale, 0.0), (k, scale, -scale)})
            for t in _WEIBULL_T:
                # float() rounds to nearest; only normal u are kept.
                with mpmath.workdps(40):
                    u = float(mpmath.mpf(t) ** (1 / mpmath.mpf(k)))
                x = u * scale
                if 2.0**-1022 <= u < math.inf and 2.0**-1022 <= x < math.inf:
                    points.add((k, scale, x))
    return sorted(points)


def _mp_weibull_t(k: mpmath.mpf, scale: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    # (x/lambda)^k with 60 extra bits, so rounding it costs nothing at the working precision.
    with mpmath.extraprec(60):
        return (x / scale) ** k


def _mp_weibull_cdf(k: mpmath.mpf, scale: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    """F(x) = -expm1(-(x/lambda)^k), 0 for x <= 0; mpmath.expm1 keeps full
    relative precision for tiny t."""
    return -mpmath.expm1(-_mp_weibull_t(k, scale, x)) if x > 0 else mpmath.mpf(0)


def _mp_weibull_sf(k: mpmath.mpf, scale: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    """1 - F(x) = exp(-(x/lambda)^k), 1 for x <= 0."""
    return mpmath.exp(-_mp_weibull_t(k, scale, x)) if x > 0 else mpmath.mpf(1)


def weibull_cdf_condition_in_t(k: float, scale: float, x: float) -> mpmath.mpf:
    """|t dF/dt / F| = t / (e^t - 1) at t = (x/lambda)^k: at most 1."""
    t = _mp_weibull_t(mpmath.mpf(k), mpmath.mpf(scale), mpmath.mpf(x))
    return t / mpmath.expm1(t)


def weibull_sf_condition_in_t(k: float, scale: float, x: float) -> mpmath.mpf:
    """|t dQ/dt / Q| = t at t = (x/lambda)^k."""
    return _mp_weibull_t(mpmath.mpf(k), mpmath.mpf(scale), mpmath.mpf(x))


def _weibull_ppf_grid() -> list[tuple[float, float, float]]:
    ps = sorted({p for _, p in _gamma_ppf_grid()})
    return [
        (k, math.ldexp(1.0, m), p)
        for k in _WEIBULL_SHAPES
        for m in _WEIBULL_SCALE_EXPONENTS
        for p in ps
    ]


def _weibull_ppf_tags(k: float, scale: float, p: float) -> list[str]:
    # The quantile is +inf at p = 1. At p = 0 it is 0, the end of the support:
    # a finite value, so not a pole.
    return [POLE] if p == 1.0 else []


def _mp_weibull_ppf(k: mpmath.mpf, scale: mpmath.mpf, p: mpmath.mpf) -> mpmath.mpf:
    """x = lambda (-log1p(-p))^(1/k); -p is exact and mpmath.log1p keeps full
    relative precision for tiny p."""
    with mpmath.extraprec(60):
        return scale * (-mpmath.log1p(-p)) ** (1 / k)


_WEIBULL_PARAMETERS_DESCRIPTION = (
    "shape k in {0.1, 0.5, 1, 1.5, 2, 2.1, 3.5, 10, 100} x scale lambda = 2^m for m in "
    "{-500, -10, 0, 10, 500}"
)
_WEIBULL_X_DESCRIPTION = (
    f"{_WEIBULL_PARAMETERS_DESCRIPTION} x x = u lambda with u the double nearest t^(1/k) for "
    "t in {1e-300, 1e-100, 1e-20, 1e-10, 1e-5, 1e-3, 0.1, 0.5, 1, 2, 5, 10, 20, 37, 50, 100, "
    "300, 700, 708.5, 740, 745.5, 1e3, 1e10, 1e300}, kept where u and x are normal and finite "
    "(so x/lambda = u exactly), plus x = 0 and x = -lambda"
)

WEIBULL_CDF = Spec(
    name="weibull_cdf",
    description=(
        "Weibull distribution cumulative distribution function 1 - exp(-(x/lambda)^k) "
        "(shape k, scale lambda)"
    ),
    inputs=("k", "lambda", "x"),
    tolerance=1e-13,
    tolerance_reason=(
        "x, k and lambda are exact doubles and lambda is a power of two, so x/lambda is exact "
        "and only t = (x/lambda)^k must be rounded (pow is within an ulp or so in any good "
        "libm), then -expm1(-t) is within an ulp. The condition number in t, t / (e^t - 1), is "
        "at most 1, so a careful method loses a few ulps at most. 1e-13 as for the other "
        "functions; results below 2.2e-308 are judged relative to that number (conventions)"
    ),
    grid_description=(
        f"{_WEIBULL_X_DESCRIPTION}; F is 0 for x <= 0 and rounds to 1 above about t = 37.4"
    ),
    grid=_weibull_x_grid,
    mpmath_fn=_mp_weibull_cdf,
    scipy_name="scipy.stats.weibull_min.cdf",
    scipy_fn=lambda k, scale, x: st.weibull_min.cdf(x, k, scale=scale),
)

WEIBULL_SF = Spec(
    name="weibull_sf",
    description="Weibull distribution survival function exp(-(x/lambda)^k) (shape k, scale lambda)",
    inputs=("k", "lambda", "x"),
    tolerance=1e-13,
    tolerance_reason=(
        "x, k and lambda are exact doubles and lambda is a power of two, so x/lambda is exact "
        "and only t = (x/lambda)^k must be rounded. A good libm's pow is within about half "
        "an ulp (glibc's bound is 0.52 ulp, 1.04 2^-53 relative). The condition number in t "
        "is t itself, 708.4 at the last normal result, so that rounding costs up to 8.2e-14 "
        "there (7.9e-14 if correctly rounded, as for expon_sf with another rate); a pow "
        "error of a full ulp would cost 1.6e-13. SciPy's worst error here is 5.4e-14. "
        "Results below 2.2e-308 are judged relative to that number (conventions)"
    ),
    grid_description=(
        f"the weibull_cdf grid: {_WEIBULL_X_DESCRIPTION}; Q is 1 for x <= 0, subnormal from "
        "about t = 708.40 and 0 above about t = 745.13"
    ),
    grid=_weibull_x_grid,
    mpmath_fn=_mp_weibull_sf,
    scipy_name="scipy.stats.weibull_min.sf",
    scipy_fn=lambda k, scale, x: st.weibull_min.sf(x, k, scale=scale),
)

WEIBULL_PPF = Spec(
    name="weibull_ppf",
    description="Weibull distribution quantile function lambda (-log(1 - p))^(1/k)",
    inputs=("k", "lambda", "p"),
    tolerance=1e-13,
    tolerance_reason=(
        "p is an exact double, so L = -log1p(-p) is within an ulp or so; raising it to 1/k "
        "multiplies that error by 1/k (at most 10 on this grid) and adds an ulp, and "
        "multiplying by lambda (a power of two) is exact. 1/k itself is not a double for most "
        "k: rounding it (or log(L) / k) costs |log(x/lambda)| 2^-53, at most 744.4 2^-53 = "
        "8.3e-14 at a normal result on this grid (p = 5e-324). 1e-13 as for the other "
        "functions; results below 2.2e-308 are judged relative to that number (conventions)"
    ),
    grid_description=(
        f"{_WEIBULL_PARAMETERS_DESCRIPTION} x the gamma_ppf probabilities: p = 0, 5e-324, "
        "1e-300, 1e-100, 1e-50, 1e-20, 1e-10, 1e-5, 1e-3, 0.01, 0.05, 0.1, 0.25, 0.4, "
        "1/2 - 1e-10, 1/2, 1/2 + 1e-10, 0.6, 0.75, 0.9, 0.95, 0.99, 0.999, 1 - 1e-5, "
        "1 - 1e-10, 1 - 1e-15 and 1; the quantile is 0 at p = 0 (the end of the support) and "
        "p = 1 is tagged pole (+inf)"
    ),
    grid=_weibull_ppf_grid,
    mpmath_fn=_mp_weibull_ppf,
    scipy_name="scipy.stats.weibull_min.ppf",
    scipy_fn=lambda k, scale, p: st.weibull_min.ppf(p, k, scale=scale),
    input_tags=_weibull_ppf_tags,
)

# --- log-normal distribution (location mu, scale sigma) ------------------------

# F(x) = Phi((ln x - mu) / sigma) for x > 0. The grid puts w = (ln x - mu) /
# sigma on the norm_cdf steps, so both tails reach complete underflow; mu and
# sigma pairs cover a narrow, a shifted and a wide distribution, keeping
# |ln x| below 160 (x stays a normal double).
_LOGNORM_PARAMETERS = ((0.0, 0.25), (-3.0, 0.5), (0.0, 1.0), (2.0, 4.0))


def _lognorm_x_grid() -> list[tuple[float, float, float]]:
    # x = the double nearest exp(mu + sigma w) for w = -40..40 step 0.5, plus
    # x = 0 and x = -1 (below the support).
    points = set()
    for mu, sigma in _LOGNORM_PARAMETERS:
        points.update({(mu, sigma, 0.0), (mu, sigma, -1.0)})
        for i in range(-80, 81):
            with mpmath.workdps(40):
                x = float(mpmath.exp(mu + sigma * mpmath.mpf(i) / 2))
            points.add((mu, sigma, x))
    return sorted(points)


def _lognorm_w(mu: mpmath.mpf, sigma: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    # (ln x - mu) / sigma with 60 extra bits, so rounding it costs nothing at the
    # working precision.
    with mpmath.extraprec(60):
        return (mpmath.log(x) - mu) / sigma


def _mp_lognorm_cdf(mu: mpmath.mpf, sigma: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    """F(x) = Phi((ln x - mu) / sigma), 0 for x <= 0."""
    return _mp_norm_cdf(_lognorm_w(mu, sigma, x)) if x > 0 else mpmath.mpf(0)


def _mp_lognorm_sf(mu: mpmath.mpf, sigma: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    """1 - F(x) = Phi(-(ln x - mu) / sigma), 1 for x <= 0."""
    return _mp_norm_sf(_lognorm_w(mu, sigma, x)) if x > 0 else mpmath.mpf(1)


def lognorm_rounding_cost(mu: float, sigma: float, x: float, upper: bool) -> mpmath.mpf:
    """Relative change of F (upper: of 1 - F) when ln x and w = (ln x - mu) / sigma
    are each rounded to a double: the condition number in w, phi(w) / Phi(+-w),
    times |ln x| / sigma + |w|, in units of 2^-53."""
    mu, sigma, x = mpmath.mpf(mu), mpmath.mpf(sigma), mpmath.mpf(x)
    w = _lognorm_w(mu, sigma, x)
    tail = _mp_norm_sf(w) if upper else _mp_norm_cdf(w)
    return mpmath.npdf(w) / tail * (abs(mpmath.log(x)) / sigma + abs(w))


def _lognorm_ppf_grid() -> list[tuple[float, float, float]]:
    ps = [p for (p,) in _norm_ppf_grid()]
    return [(mu, sigma, p) for mu, sigma in _LOGNORM_PARAMETERS for p in ps]


def _lognorm_ppf_tags(mu: float, sigma: float, p: float) -> list[str]:
    # The quantile is +inf at p = 1. At p = 0 it is 0, the end of the support:
    # a finite value, so not a pole.
    return [POLE] if p == 1.0 else []


def _mp_lognorm_ppf(mu: mpmath.mpf, sigma: mpmath.mpf, p: mpmath.mpf) -> mpmath.mpf:
    """x = exp(mu + sigma Phi^-1(p)), 0 at p = 0."""
    if p == 0:
        return mpmath.mpf(0)
    with mpmath.extraprec(60):
        return mpmath.exp(mu + sigma * _mp_norm_ppf(p))


_LOGNORM_PARAMETERS_DESCRIPTION = "(mu, sigma) in {(0, 0.25), (-3, 0.5), (0, 1), (2, 4)}"
_LOGNORM_X_DESCRIPTION = (
    f"{_LOGNORM_PARAMETERS_DESCRIPTION} x x = the double nearest exp(mu + sigma w) for "
    "w = -40..40 step 0.5, plus x = 0 and x = -1"
)

LOGNORM_CDF = Spec(
    name="lognorm_cdf",
    description=(
        "Log-normal distribution cumulative distribution function Phi((ln x - mu) / sigma) "
        "(location mu, scale sigma)"
    ),
    inputs=("mu", "sigma", "x"),
    tolerance=8e-13,
    tolerance_reason=(
        "x is an exact double but ln x is not: rounding ln x costs |ln x| 2^-53 in w = "
        "(ln x - mu) / sigma after dividing by sigma, and rounding w costs |w| 2^-53. Phi's "
        "condition number in w, phi(w) / Phi(w), is about |w| in the lower tail, so a method "
        "that rounds ln x and w loses (|ln x| / sigma + |w|) phi(w) / Phi(w) 2^-53, at most "
        "3.4e-13 at a normal result on this grid (mu = -3, sigma = 0.5, w = -37.5); 8e-13 "
        "is 2.35x that, the margin norm_cdf keeps (4e-13 over its 1.6e-13: 2.5x) for "
        "roundings of up to an ulp rather than half an ulp. SciPy flushes the subnormal "
        "result at w = -38 to 0. Results below 2.2e-308 are judged relative to that number "
        "(conventions)"
    ),
    grid_description=(
        f"{_LOGNORM_X_DESCRIPTION}; F is 0 for x <= 0, subnormal from about w = -37.52, 0 "
        "below about w = -38.49 and rounds to 1 above about w = 8.3"
    ),
    grid=_lognorm_x_grid,
    mpmath_fn=_mp_lognorm_cdf,
    scipy_name="scipy.stats.lognorm.cdf",
    scipy_fn=lambda mu, sigma, x: st.lognorm.cdf(x, sigma, scale=math.exp(mu)),
)

LOGNORM_SF = Spec(
    name="lognorm_sf",
    description=(
        "Log-normal distribution survival function Phi(-(ln x - mu) / sigma) "
        "(location mu, scale sigma)"
    ),
    inputs=("mu", "sigma", "x"),
    tolerance=8e-13,
    tolerance_reason=(
        "The reasoning of lognorm_cdf mirrored: rounding ln x and w = (ln x - mu) / sigma "
        "costs (|ln x| / sigma + |w|) phi(w) / Phi(-w) 2^-53, about |w| (|ln x| / sigma + "
        "|w|) 2^-53 in the upper tail, at most 3.2e-13 at a normal result on this grid "
        "(mu = 2, sigma = 4, w = 37.5); 8e-13 as for lognorm_cdf (2.5x). SciPy flushes the "
        "subnormal result at w = 38 to 0. Results below 2.2e-308 are judged relative to that "
        "number (conventions)"
    ),
    grid_description=(
        f"the lognorm_cdf grid: {_LOGNORM_X_DESCRIPTION}; 1 - F is 1 for x <= 0, subnormal "
        "from about w = 37.52, 0 above about w = 38.49 and rounds to 1 below about w = -8.3"
    ),
    grid=_lognorm_x_grid,
    mpmath_fn=_mp_lognorm_sf,
    scipy_name="scipy.stats.lognorm.sf",
    scipy_fn=lambda mu, sigma, x: st.lognorm.sf(x, sigma, scale=math.exp(mu)),
)

LOGNORM_PPF = Spec(
    name="lognorm_ppf",
    description="Log-normal distribution quantile function exp(mu + sigma Phi^-1(p))",
    inputs=("mu", "sigma", "p"),
    tolerance=1e-13,
    tolerance_reason=(
        "The quantile is exp(y) with y = mu + sigma Phi^-1(p), so an absolute error in y is "
        "the relative error of the result. Rounding y costs |y| 2^-53, and a normal quantile "
        "q good to a few ulps (norm_ppf: within 2^-53 x 2.4 for statrs and SciPy) costs "
        "sigma |q| times that; |y| and sigma |q| are at most 152 and 154 on this grid "
        "(mu = 2, sigma = 4, p = 5e-324), so a careful method stays within about 6e-14. "
        "1e-13 as for the other quantiles; results below 2.2e-308 are judged relative to "
        "that number (conventions)"
    ),
    grid_description=(
        f"{_LOGNORM_PARAMETERS_DESCRIPTION} x the norm_ppf probabilities: p = 10^-k for "
        "k = 1..20 and 30..300 step 10, the doubles nearest 1 - 10^-k for k = 1..16, i/64 for "
        "i = 0..64, 1/2 +- 10^-k for k = 5, 10, 15, and 5e-324, 1e-310, 2^-1022; the "
        "quantile is 0 at p = 0 (the end of the support) and p = 1 is tagged pole (+inf)"
    ),
    grid=_lognorm_ppf_grid,
    mpmath_fn=_mp_lognorm_ppf,
    scipy_name="scipy.stats.lognorm.ppf",
    scipy_fn=lambda mu, sigma, p: st.lognorm.ppf(p, sigma, scale=math.exp(mu)),
    input_tags=_lognorm_ppf_tags,
)

# --- Pareto distribution (shape alpha, scale x_m) -------------------------------

# F(x) = 1 - (x_m/x)^alpha for x >= x_m. Scales are powers of two and every
# grid x is u x_m with u a double or a power of two times one, so x/x_m is
# exact as a real number (it need not be a double: u = 2^1100 is not).
# Shape 2^-5 makes 1/alpha = 32 exact, so its quantile carries no rounding of
# the exponent; its quantile at x_m = 2^-500 is moderate although
# (1 - p)^(-1/alpha) overflows.
_PARETO_SHAPES = (2.0**-5, 0.1, 0.5, 1.0, 1.5, 2.0, 3.5, 10.0, 100.0)
_PARETO_SCALE_EXPONENTS = (-500, -10, 0, 10, 500)
# u = x/x_m as (mantissa, power of two): just above the support start, where
# 1 - (x_m/x)^alpha cancels; the bulk; and far tails, where x_m/x is subnormal
# (1.1 2^-1030, 1.1 2^-1060) or below the smallest double (2^-1100, 2^-1500)
# while (x_m/x)^alpha is not for small shapes.
_PARETO_U = tuple((u, 0) for u in (
    1.0, 1 + 2.0**-52, 1 + 1e-15, 1 + 1e-10, 1 + 1e-5, 1.001, 1.1, 1.5, 2.0, 5.0, 10.0, 100.0,
    1e5, 1e10, 1e20, 1e50, 1e100, 1e200, 1e300,
)) + ((1.1, 1030), (1.1, 1060), (1.0, 1100), (1.0, 1500))  # fmt: skip


def _pareto_x_grid() -> list[tuple[float, float, float]]:
    # x = ldexp(mantissa, e) x_m, kept where x is normal and finite (then x/x_m
    # is exactly mantissa 2^e). Below the support: x = x_m (1 - 2^-53), x_m/2,
    # 0 and -x_m.
    points = set()
    for alpha in _PARETO_SHAPES:
        for m in _PARETO_SCALE_EXPONENTS:
            xm = math.ldexp(1.0, m)
            below = (xm * (1 - 2.0**-53), xm / 2, 0.0, -xm)
            points.update((alpha, xm, x) for x in below)
            for mantissa, e in _PARETO_U:
                # frexp's exponent: mantissa 2^(m + e) is below 2^top (ldexp raises past 2^1024).
                top = math.frexp(mantissa)[1] + m + e
                x = math.ldexp(mantissa, m + e) if top <= 1024 else math.inf
                if 2.0**-1022 <= x < math.inf:
                    points.add((alpha, xm, x))
    return sorted(points)


def _mp_pareto_t(alpha: mpmath.mpf, xm: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    # alpha log(x/x_m) with 60 extra bits; mpmath.log keeps full relative
    # precision for x/x_m just above 1 (x/x_m - 1 is exact at this precision).
    with mpmath.extraprec(60):
        return alpha * mpmath.log(x / xm)


def _mp_pareto_cdf(alpha: mpmath.mpf, xm: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    """F(x) = -expm1(-alpha log(x/x_m)), 0 for x < x_m; mpmath.expm1 keeps full
    relative precision for x just above x_m."""
    return -mpmath.expm1(-_mp_pareto_t(alpha, xm, x)) if x >= xm else mpmath.mpf(0)


def _mp_pareto_sf(alpha: mpmath.mpf, xm: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    """1 - F(x) = (x_m/x)^alpha = exp(-alpha log(x/x_m)), 1 for x < x_m."""
    return mpmath.exp(-_mp_pareto_t(alpha, xm, x)) if x >= xm else mpmath.mpf(1)


def pareto_cdf_condition_in_t(alpha: float, xm: float, x: float) -> mpmath.mpf:
    """|t dF/dt / F| = t / (e^t - 1) at t = alpha log(x/x_m) > 0: at most 1."""
    t = _mp_pareto_t(mpmath.mpf(alpha), mpmath.mpf(xm), mpmath.mpf(x))
    return t / mpmath.expm1(t)


def pareto_sf_condition_in_t(alpha: float, xm: float, x: float) -> mpmath.mpf:
    """|t dQ/dt / Q| = t at t = alpha log(x/x_m)."""
    return _mp_pareto_t(mpmath.mpf(alpha), mpmath.mpf(xm), mpmath.mpf(x))


def _pareto_ppf_grid() -> list[tuple[float, float, float]]:
    ps = sorted({p for _, p in _gamma_ppf_grid()})
    return [
        (alpha, math.ldexp(1.0, m), p)
        for alpha in _PARETO_SHAPES
        for m in _PARETO_SCALE_EXPONENTS
        for p in ps
    ]


def _pareto_ppf_tags(alpha: float, xm: float, p: float) -> list[str]:
    # The quantile is +inf at p = 1. At p = 0 it is x_m, the start of the
    # support: a finite value, so not a pole.
    return [POLE] if p == 1.0 else []


def _mp_pareto_ppf(alpha: mpmath.mpf, xm: mpmath.mpf, p: mpmath.mpf) -> mpmath.mpf:
    """x = x_m exp(-log1p(-p) / alpha); -p is exact and mpmath.log1p keeps full
    relative precision for tiny p."""
    with mpmath.extraprec(60):
        return xm * mpmath.exp(-mpmath.log1p(-p) / alpha)


_PARETO_PARAMETERS_DESCRIPTION = (
    "shape alpha in {2^-5, 0.1, 0.5, 1, 1.5, 2, 3.5, 10, 100} x scale x_m = 2^m for m in "
    "{-500, -10, 0, 10, 500}"
)
_PARETO_X_DESCRIPTION = (
    f"{_PARETO_PARAMETERS_DESCRIPTION} x x = u x_m for u in {{1, 1 + 2^-52, 1 + 1e-15, "
    "1 + 1e-10, 1 + 1e-5, 1.001, 1.1, 1.5, 2, 5, 10, 100, 1e5, 1e10, 1e20, 1e50, 1e100, "
    "1e200, 1e300, 1.1 2^1030, 1.1 2^1060, 2^1100, 2^1500}, kept where x is normal and "
    "finite (so x/x_m = u exactly as a real number), plus x = x_m (1 - 2^-53), x_m/2, 0 "
    "and -x_m below the support"
)

PARETO_CDF = Spec(
    name="pareto_cdf",
    description=(
        "Pareto distribution cumulative distribution function 1 - (x_m/x)^alpha "
        "(shape alpha, scale x_m)"
    ),
    inputs=("alpha", "xm", "x"),
    tolerance=1e-13,
    tolerance_reason=(
        "x, alpha and x_m are exact doubles and x_m is a power of two, so x/x_m is exact "
        "(where it is a double; otherwise log x - log x_m is within an ulp of log(x/x_m) "
        "relative, as no cancellation occurs there) and x/x_m - 1 is exact for x/x_m <= 2; "
        "t = alpha log1p(x/x_m - 1) is then within a few ulps, and -expm1(-t) adds an ulp. "
        "The condition number in t, t / (e^t - 1), is at most 1, so a careful method loses "
        "a few ulps at most. 1e-13 as for the other functions; results below 2.2e-308 are "
        "judged relative to that number (conventions)"
    ),
    grid_description=(
        f"{_PARETO_X_DESCRIPTION}; F is 0 for x < x_m and rounds to 1 above about t = 37.4 "
        "with t = alpha log(x/x_m)"
    ),
    grid=_pareto_x_grid,
    mpmath_fn=_mp_pareto_cdf,
    scipy_name="scipy.stats.pareto.cdf",
    scipy_fn=lambda alpha, xm, x: st.pareto.cdf(x, alpha, scale=xm),
)

PARETO_SF = Spec(
    name="pareto_sf",
    description="Pareto distribution survival function (x_m/x)^alpha (shape alpha, scale x_m)",
    inputs=("alpha", "xm", "x"),
    tolerance=1e-13,
    tolerance_reason=(
        "x, alpha and x_m are exact doubles and x_m is a power of two. The condition number "
        "in t = alpha log(x/x_m) is t itself, 708.4 at the last normal result, so rounding "
        "t once costs up to 7.9e-14 there (as for weibull_sf); where x_m/x is a normal "
        "double, pow(x_m/x, alpha) costs only alpha ulps (at most 100, 1.1e-14) plus one. "
        "Results below 2.2e-308 are judged relative to that number (conventions)"
    ),
    grid_description=(
        f"the pareto_cdf grid: {_PARETO_X_DESCRIPTION}; Q is 1 for x < x_m, subnormal from "
        "about t = 708.40 and 0 above about t = 745.13 with t = alpha log(x/x_m)"
    ),
    grid=_pareto_x_grid,
    mpmath_fn=_mp_pareto_sf,
    scipy_name="scipy.stats.pareto.sf",
    scipy_fn=lambda alpha, xm, x: st.pareto.sf(x, alpha, scale=xm),
)

PARETO_PPF = Spec(
    name="pareto_ppf",
    description="Pareto distribution quantile function x_m (1 - p)^(-1/alpha)",
    inputs=("alpha", "xm", "p"),
    tolerance=1e-13,
    tolerance_reason=(
        "p is an exact double; 1 - p is exact for p >= 1/2, and below that rounding it costs "
        "at most 2^-53 / alpha (3.6e-15 for alpha = 2^-5) in the result. x_m (1 - p)^(-1/alpha) "
        "is then one pow, within an ulp or so, and multiplying by x_m (a power of two) is "
        "exact. 1/alpha is exact for alpha in {2^-5, 0.5, 1, 2}; for the other shapes "
        "rounding it costs |log(x/x_m)| 2^-53, at most 345.4 2^-53 = 3.8e-14 at a normal "
        "result on this grid (alpha = 0.1, p = 1 - 1e-15). 1e-13 as for the other functions; "
        "results below 2.2e-308 are judged relative to that number (conventions)"
    ),
    grid_description=(
        f"{_PARETO_PARAMETERS_DESCRIPTION} x the gamma_ppf probabilities: p = 0, 5e-324, "
        "1e-300, 1e-100, 1e-50, 1e-20, 1e-10, 1e-5, 1e-3, 0.01, 0.05, 0.1, 0.25, 0.4, "
        "1/2 - 1e-10, 1/2, 1/2 + 1e-10, 0.6, 0.75, 0.9, 0.95, 0.99, 0.999, 1 - 1e-5, "
        "1 - 1e-10, 1 - 1e-15 and 1; the quantile is x_m at p = 0 (the start of the "
        "support) and p = 1 is tagged pole (+inf)"
    ),
    grid=_pareto_ppf_grid,
    mpmath_fn=_mp_pareto_ppf,
    scipy_name="scipy.stats.pareto.ppf",
    scipy_fn=lambda alpha, xm, p: st.pareto.ppf(p, alpha, scale=xm),
    input_tags=_pareto_ppf_tags,
)

# --- Gumbel distribution (location mu, scale beta) ------------------------------

# F(x) = exp(-exp(-z)) with z = (x - mu) / beta. Scales are powers of two and
# every grid x is mu + beta z exactly with z a double, so x - mu = beta z is an
# exact double and z carries no rounding. The pairs cover the standard
# distribution, tiny and huge scales, two shifted ones and a location and scale
# near the largest double, where x - mu overflows although z is moderate.
_GUMBEL_PARAMETERS = (
    (0.0, 1.0), (0.0, 2.0**-500), (0.0, 2.0**500), (-10.0, 0.25), (100.0, 8.0),
    (-(2.0**1023), 2.0**1023),
)  # fmt: skip
# z: the bulk in steps of 1/4 (the lower tail, where F underflows below about
# z = -6.6, is steep); far tails (Q is subnormal from about z = 708.4 and 0
# above about z = 745.1); and points next to 0.
_GUMBEL_Z = tuple(
    sorted(
        {i / 4 for i in range(-28, 161)}
        | {-1e3, -100.0, -20.0, -10.0, -8.0, -7.5}
        | {50.0, 100.0, 200.0, 500.0, 700.0, 708.0, 708.5, 709.0, 710.0, 720.0, 740.0}
        | {745.0, 746.0, 800.0, 1e3, 1e5, 1e10, 1e100, 1e300}
        | {s * 2.0**-30 for s in (-1, 1)}
    )
)


def _gumbel_x_grid() -> list[tuple[float, float, float]]:
    # x = mu + beta z, kept where it is an exact, finite double that is 0 or
    # normal.
    points = []
    for mu, beta in _GUMBEL_PARAMETERS:
        for z in _GUMBEL_Z:
            # 2200 bits hold mu + beta z exactly for every double on this grid.
            with mpmath.workprec(2200):
                exact = mpmath.mpf(mu) + mpmath.mpf(beta) * mpmath.mpf(z)
                if abs(exact) >= mpmath.mpf(2) ** 1024:
                    continue
                x = float(exact)
                if mpmath.mpf(x) == exact and (x == 0 or abs(x) >= 2.0**-1022):
                    points.append((mu, beta, x))
    return sorted(points)


def _gumbel_z(mu: mpmath.mpf, beta: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    # (x - mu) / beta with 60 extra bits (exact on the grid).
    with mpmath.extraprec(60):
        return (x - mu) / beta


def _mp_gumbel_cdf(mu: mpmath.mpf, beta: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    """F(x) = exp(-exp(-z)) with z = (x - mu) / beta."""
    with mpmath.extraprec(60):
        return mpmath.exp(-mpmath.exp(-_gumbel_z(mu, beta, x)))


def _mp_gumbel_sf(mu: mpmath.mpf, beta: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    """1 - F(x) = -expm1(-exp(-z)); mpmath.expm1 keeps full relative precision in
    the upper tail, where exp(-z) is tiny."""
    with mpmath.extraprec(60):
        return -mpmath.expm1(-mpmath.exp(-_gumbel_z(mu, beta, x)))


def gumbel_cdf_condition_in_w(mu: float, beta: float, x: float) -> mpmath.mpf:
    """|w dF/dw / F| = w at w = exp(-z): F = exp(-w)."""
    return mpmath.exp(-_gumbel_z(mpmath.mpf(mu), mpmath.mpf(beta), mpmath.mpf(x)))


def gumbel_sf_condition_in_w(mu: float, beta: float, x: float) -> mpmath.mpf:
    """|w dQ/dw / Q| = w / (e^w - 1) at w = exp(-z): at most 1."""
    w = gumbel_cdf_condition_in_w(mu, beta, x)
    return w / mpmath.expm1(w)


# The quantile mu - beta log(-log p) is 0 at p = 1/e for mu = 0, where
# log(-log p) cancels: the doubles nearest 1/e and 1/e +- 10^-k probe it.
_GUMBEL_NEAR_INV_E = tuple(
    sorted(
        [float(mpmath.exp(-1))]
        + [float(mpmath.exp(-1) + s * mpmath.mpf(10) ** -k) for k in (5, 10, 15) for s in (-1, 1)]
    )
)


def _gumbel_ppf_grid() -> list[tuple[float, float, float]]:
    ps = sorted({p for _, p in _gamma_ppf_grid()} | set(_GUMBEL_NEAR_INV_E))
    return [(mu, beta, p) for mu, beta in _GUMBEL_PARAMETERS for p in ps]


def _gumbel_ppf_tags(mu: float, beta: float, p: float) -> list[str]:
    # The quantile is -inf at p = 0 and +inf at p = 1.
    return [POLE] if p in (0.0, 1.0) else []


def _mp_gumbel_ppf(mu: mpmath.mpf, beta: mpmath.mpf, p: mpmath.mpf) -> mpmath.mpf:
    """x = mu - beta log(-log p). Near p = 1/e, -log p is close to 1 and its log
    cancels: |1 + log p| is at least 1e-17 on this grid, so the cancellation
    costs about 57 of the 60 extra bits (tested)."""
    with mpmath.extraprec(60):
        return mu - beta * mpmath.log(-mpmath.log(p))


_GUMBEL_PARAMETERS_DESCRIPTION = (
    "(mu, beta) in {(0, 1), (0, 2^-500), (0, 2^500), (-10, 1/4), (100, 8), (-2^1023, 2^1023)}"
)
_GUMBEL_X_DESCRIPTION = (
    f"{_GUMBEL_PARAMETERS_DESCRIPTION} x x = mu + beta z for z = -7..40 step 1/4, z in "
    "{-1000, -100, -20, -10, -8, -7.5, 50, 100, 200, 500, 700, 708, 708.5, 709, 710, 720, "
    "740, 745, 746, 800, 1000, 1e5, 1e10, 1e100, 1e300} and z = +-2^-30, kept where x is an "
    "exact, finite double that is 0 or normal (so z = (x - mu) / beta is exact)"
)

GUMBEL_CDF = Spec(
    name="gumbel_cdf",
    description=(
        "Gumbel distribution cumulative distribution function exp(-exp(-(x - mu) / beta)) "
        "(location mu, scale beta)"
    ),
    inputs=("mu", "beta", "x"),
    tolerance=1e-13,
    tolerance_reason=(
        "x, mu and beta are exact doubles, beta is a power of two and x - mu = beta z with z "
        "a double, so z = (x - mu) / beta is exact. F = exp(-w) with w = exp(-z) has "
        "condition number w in w, at most 708.4 at a normal result, so rounding w once costs "
        "up to 7.9e-14 there (as for weibull_sf), and the outer exp adds an ulp. This assumes "
        "an exp within about half an ulp (as glibc's is); one good only to 1 ulp could lose "
        "about 1.5e-13 at the grid's worst point (w = 665), which would not by itself be a "
        "bug. 1e-13 as for the other functions; results below 2.2e-308 are judged relative "
        "to that number (conventions)"
    ),
    grid_description=(
        f"{_GUMBEL_X_DESCRIPTION}; F is subnormal from about z = -6.56, 0 below about "
        "z = -6.61 and rounds to 1 above about z = 36.7"
    ),
    grid=_gumbel_x_grid,
    mpmath_fn=_mp_gumbel_cdf,
    scipy_name="scipy.stats.gumbel_r.cdf",
    scipy_fn=lambda mu, beta, x: st.gumbel_r.cdf(x, loc=mu, scale=beta),
)

GUMBEL_SF = Spec(
    name="gumbel_sf",
    description=(
        "Gumbel distribution survival function -expm1(-exp(-(x - mu) / beta)) "
        "(location mu, scale beta)"
    ),
    inputs=("mu", "beta", "x"),
    tolerance=1e-13,
    tolerance_reason=(
        "z = (x - mu) / beta is exact on this grid (see gumbel_cdf). Q = -expm1(-w) with "
        "w = exp(-z) has condition number w / (e^w - 1), at most 1, in w, so rounding w and "
        "the expm1 cost a few ulps. 1e-13 as for the other functions; results below "
        "2.2e-308 are judged relative to that number (conventions)"
    ),
    grid_description=(
        f"the gumbel_cdf grid: {_GUMBEL_X_DESCRIPTION}; Q rounds to 1 below about z = -3.6, "
        "is subnormal from about z = 708.4 and 0 above about z = 745.1"
    ),
    grid=_gumbel_x_grid,
    mpmath_fn=_mp_gumbel_sf,
    scipy_name="scipy.stats.gumbel_r.sf",
    scipy_fn=lambda mu, beta, x: st.gumbel_r.sf(x, loc=mu, scale=beta),
)

GUMBEL_PPF = Spec(
    name="gumbel_ppf",
    description="Gumbel distribution quantile function mu - beta log(-log p)",
    inputs=("mu", "beta", "p"),
    tolerance=1e-13,
    tolerance_reason=(
        "p is an exact double. A careful method forms L = log(-log p) to a few ulps "
        "relative, also near p = 1/e where -log p is close to 1 (for example L = "
        "log1p(-log1p(d)) with d = e p - 1 formed in double-double); then mu - beta L costs "
        "(|mu| + |beta L|) / |mu - beta L| ulps, at most about 14 on this grid (mu = -10, "
        "beta = 1/4, p = 1 - 1e-15), 1.6e-15. 1e-13 as for the other quantiles"
    ),
    grid_description=(
        f"{_GUMBEL_PARAMETERS_DESCRIPTION} x the gamma_ppf probabilities (p = 0, 5e-324, "
        "1e-300, 1e-100, 1e-50, 1e-20, 1e-10, 1e-5, 1e-3, 0.01, 0.05, 0.1, 0.25, 0.4, "
        "1/2 - 1e-10, 1/2, 1/2 + 1e-10, 0.6, 0.75, 0.9, 0.95, 0.99, 0.999, 1 - 1e-5, "
        "1 - 1e-10, 1 - 1e-15 and 1) and the doubles nearest 1/e and 1/e +- 10^-k for "
        "k = 5, 10, 15, where the quantile is near 0 for mu = 0; p = 0 and 1 are tagged pole "
        "(-inf and +inf), quantiles beyond the largest double are tagged overflow"
    ),
    grid=_gumbel_ppf_grid,
    mpmath_fn=_mp_gumbel_ppf,
    scipy_name="scipy.stats.gumbel_r.ppf",
    scipy_fn=lambda mu, beta, p: st.gumbel_r.ppf(p, loc=mu, scale=beta),
    input_tags=_gumbel_ppf_tags,
)

# --- Laplace distribution (location mu, scale b) --------------------------------

# F(x) = e^z / 2 for z < 0 and 1 - e^-z / 2 for z >= 0, with z = (x - mu) / b.
# The Gumbel pairs, for the same reasons: scales are powers of two and every
# grid x is mu + b z exactly, so z is exact; the last pair puts x - mu above
# the largest double although z is moderate.
_LAPLACE_PARAMETERS = _GUMBEL_PARAMETERS
# z: the bulk in steps of 1/4 on both sides (F rounds to 1 above about
# z = 36.7, Q below about z = -36.7); both far tails (the smaller of F and Q is
# subnormal from about |z| = 707.7 and 0 from about |z| = 744.4); and points
# next to 0.
_LAPLACE_Z = tuple(
    sorted(
        {i / 4 for i in range(-160, 161)}
        | {
            s * t
            for s in (-1, 1)
            for t in (50.0, 100.0, 200.0, 500.0, 700.0, 707.0, 708.0, 709.0, 710.0, 720.0, 740.0,
                      744.0, 745.0, 746.0, 800.0, 1e3, 1e5, 1e10, 1e100, 1e300, 2.0**-30, 2.0**-60)
        }
    )
)  # fmt: skip


def _laplace_x_grid() -> list[tuple[float, float, float]]:
    # x = mu + b z, kept where it is an exact, finite double that is 0 or normal.
    points = []
    for mu, b in _LAPLACE_PARAMETERS:
        for z in _LAPLACE_Z:
            # 2200 bits hold mu + b z exactly for every double on this grid.
            with mpmath.workprec(2200):
                exact = mpmath.mpf(mu) + mpmath.mpf(b) * mpmath.mpf(z)
                if abs(exact) >= mpmath.mpf(2) ** 1024:
                    continue
                x = float(exact)
                if mpmath.mpf(x) == exact and (x == 0 or abs(x) >= 2.0**-1022):
                    points.append((mu, b, x))
    return sorted(points)


def _mp_laplace_cdf(mu: mpmath.mpf, b: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    """F(x) = e^z / 2 for z < 0 and 1 - e^-z / 2 for z >= 0 (at least 1/2, so the
    subtraction does not cancel)."""
    with mpmath.extraprec(60):
        z = (x - mu) / b
        return mpmath.exp(z) / 2 if z < 0 else 1 - mpmath.exp(-z) / 2


def _mp_laplace_sf(mu: mpmath.mpf, b: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    """Q(x) = F(mu - (x - mu)): the distribution is symmetric about mu."""
    with mpmath.extraprec(60):
        return _mp_laplace_cdf(mu, b, 2 * mu - x)


def _laplace_ppf_grid() -> list[tuple[float, float, float]]:
    # The gamma_ppf probabilities and the doubles next to 1/2, where the
    # quantile is mu + b log(2p) with 2p next to 1.
    ps = sorted({p for _, p in _gamma_ppf_grid()} | {0.5 - 2.0**-54, 0.5 + 2.0**-53})
    return [(mu, b, p) for mu, b in _LAPLACE_PARAMETERS for p in ps]


def _laplace_ppf_tags(mu: float, b: float, p: float) -> list[str]:
    # The quantile is -inf at p = 0 and +inf at p = 1.
    return [POLE] if p in (0.0, 1.0) else []


def _mp_laplace_ppf(mu: mpmath.mpf, b: mpmath.mpf, p: mpmath.mpf) -> mpmath.mpf:
    """x = mu + b log(2p) for p <= 1/2 and mu - b log(2 - 2p) for p > 1/2."""
    with mpmath.extraprec(60):
        return mu + b * mpmath.log(2 * p) if p <= 0.5 else mu - b * mpmath.log(2 - 2 * p)


def laplace_ppf_cancellation(mu: float, b: float, p: float) -> mpmath.mpf:
    """(|mu| + |b L|) / |mu + b L| with b L the quantile's log part: the ulps that
    adding mu to a rounded b L can cost."""
    m = mpmath.mpf(mu)
    x = _mp_laplace_ppf(m, mpmath.mpf(b), mpmath.mpf(p))
    return (abs(m) + abs(x - m)) / abs(x)


_LAPLACE_PARAMETERS_DESCRIPTION = (
    "(mu, b) in {(0, 1), (0, 2^-500), (0, 2^500), (-10, 1/4), (100, 8), (-2^1023, 2^1023)}"
)
_LAPLACE_X_DESCRIPTION = (
    f"{_LAPLACE_PARAMETERS_DESCRIPTION} x x = mu + b z for z = -40..40 step 1/4, "
    "z = +-{50, 100, 200, 500, 700, 707, 708, 709, 710, 720, 740, 744, 745, 746, 800, 1000, "
    "1e5, 1e10, 1e100, 1e300} and z = +-2^-30, +-2^-60, kept where x is an exact, finite double "
    "that is 0 or normal (so z = (x - mu) / b is exact)"
)

LAPLACE_CDF = Spec(
    name="laplace_cdf",
    description=(
        "Laplace distribution cumulative distribution function e^z / 2 (z < 0), "
        "1 - e^-z / 2 (z >= 0), z = (x - mu) / b (location mu, scale b)"
    ),
    inputs=("mu", "b", "x"),
    tolerance=1e-13,
    tolerance_reason=(
        "x, mu and b are exact doubles, b is a power of two and x - mu = b z with z a double, "
        "so z is exact; exp of an exact argument is within an ulp, and for z >= 0 the result "
        "is at least 1/2, so 1 - e^-z / 2 adds at most an ulp. 1e-13 as for the other "
        "functions; results below 2.2e-308 are judged relative to that number (conventions)"
    ),
    grid_description=(
        f"{_LAPLACE_X_DESCRIPTION}; F is subnormal from about z = -707.7, 0 below about "
        "z = -744.4 and rounds to 1 above about z = 36.7"
    ),
    grid=_laplace_x_grid,
    mpmath_fn=_mp_laplace_cdf,
    scipy_name="scipy.stats.laplace.cdf",
    scipy_fn=lambda mu, b, x: st.laplace.cdf(x, loc=mu, scale=b),
)

LAPLACE_SF = Spec(
    name="laplace_sf",
    description=(
        "Laplace distribution survival function 1 - e^z / 2 (z < 0), e^-z / 2 (z >= 0), "
        "z = (x - mu) / b (location mu, scale b)"
    ),
    inputs=("mu", "b", "x"),
    tolerance=1e-13,
    tolerance_reason=(
        "the mirror image of laplace_cdf (Q(x) = F(2 mu - x)), with the same exact z and the "
        "same rounding. 1e-13 as for the other functions; results below 2.2e-308 are judged "
        "relative to that number (conventions)"
    ),
    grid_description=(
        f"the laplace_cdf grid: {_LAPLACE_X_DESCRIPTION}; Q rounds to 1 below about "
        "z = -36.7, is subnormal from about z = 707.7 and 0 above about z = 744.4"
    ),
    grid=_laplace_x_grid,
    mpmath_fn=_mp_laplace_sf,
    scipy_name="scipy.stats.laplace.sf",
    scipy_fn=lambda mu, b, x: st.laplace.sf(x, loc=mu, scale=b),
)

LAPLACE_PPF = Spec(
    name="laplace_ppf",
    description=(
        "Laplace distribution quantile function mu + b log(2p) (p <= 1/2), "
        "mu - b log(2 - 2p) (p > 1/2)"
    ),
    inputs=("mu", "b", "p"),
    tolerance=1e-13,
    tolerance_reason=(
        "p is an exact double, and so are 2p and 2 - 2p (Sterbenz), so a careful method forms "
        "L = log(2p) or log(2 - 2p) within an ulp; then mu + b L costs (|mu| + |b L|) / "
        "|mu + b L| ulps, at most about 14 on this grid (mu = 100, b = 8, p = 1e-5; tested), "
        "1.6e-15. 1e-13 as for the other quantiles"
    ),
    grid_description=(
        f"{_LAPLACE_PARAMETERS_DESCRIPTION} x the gamma_ppf probabilities (p = 0, 5e-324, "
        "1e-300, 1e-100, 1e-50, 1e-20, 1e-10, 1e-5, 1e-3, 0.01, 0.05, 0.1, 0.25, 0.4, "
        "1/2 - 1e-10, 1/2, 1/2 + 1e-10, 0.6, 0.75, 0.9, 0.95, 0.99, 0.999, 1 - 1e-5, "
        "1 - 1e-10, 1 - 1e-15 and 1) and the doubles next to 1/2 (1/2 - 2^-54, 1/2 + 2^-53); "
        "p = 0 and 1 are tagged pole (-inf and +inf), quantiles beyond the largest double are "
        "tagged overflow"
    ),
    grid=_laplace_ppf_grid,
    mpmath_fn=_mp_laplace_ppf,
    scipy_name="scipy.stats.laplace.ppf",
    scipy_fn=lambda mu, b, p: st.laplace.ppf(p, loc=mu, scale=b),
    input_tags=_laplace_ppf_tags,
)

# --- Cauchy distribution (location mu, scale b) ---------------------------------

# F(x) = 1/2 + atan(z) / pi with z = (x - mu) / b. The Gumbel pairs, for the
# same reasons: scales are powers of two and every grid x is mu + b z exactly,
# so z is exact; the last pair puts x - mu above the largest double although z
# is moderate.
_CAUCHY_PARAMETERS = _GUMBEL_PARAMETERS
# z: the bulk in steps of 1/4 on both sides; both heavy tails, where the smaller
# of F and Q is about 1 / (pi |z|) (so 1/2 + atan(z) / pi loses about log10 |z|
# digits, and all of them from about |z| = 1e16), down to subnormal from about
# |z| = 1.4e307; and points next to 0.
_CAUCHY_Z = tuple(
    sorted(
        {i / 4 for i in range(-160, 161)}
        | {
            s * t
            for s in (-1, 1)
            for t in (50.0, 100.0, 1e3, 1e4, 1e5, 1e8, 1e10, 1e15, 1e16, 1e17, 1e20, 1e50, 1e100,
                      1e300, 1e305, 1e308, 2.0**-30, 2.0**-60)
        }
    )
)  # fmt: skip


def _cauchy_x_grid() -> list[tuple[float, float, float]]:
    # x = mu + b z, kept where it is an exact, finite double that is 0 or normal.
    points = []
    for mu, b in _CAUCHY_PARAMETERS:
        for z in _CAUCHY_Z:
            # 2200 bits hold mu + b z exactly for every double on this grid.
            with mpmath.workprec(2200):
                exact = mpmath.mpf(mu) + mpmath.mpf(b) * mpmath.mpf(z)
                if abs(exact) >= mpmath.mpf(2) ** 1024:
                    continue
                x = float(exact)
                if mpmath.mpf(x) == exact and (x == 0 or abs(x) >= 2.0**-1022):
                    points.append((mu, b, x))
    return sorted(points)


def _mp_cauchy_cdf(mu: mpmath.mpf, b: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    """F(x) = acot(-z) / pi for z < 0 and 1 - acot(z) / pi for z >= 0 (the same as
    1/2 + atan(z) / pi, without its cancellation in the lower tail; for z >= 0 the
    result is at least 1/2, so the subtraction does not cancel)."""
    with mpmath.extraprec(60):
        z = (x - mu) / b
        return mpmath.acot(-z) / mpmath.pi if z < 0 else 1 - mpmath.acot(z) / mpmath.pi


def _mp_cauchy_sf(mu: mpmath.mpf, b: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    """Q(x) = F(mu - (x - mu)): the distribution is symmetric about mu."""
    with mpmath.extraprec(60):
        return _mp_cauchy_cdf(mu, b, 2 * mu - x)


def _cauchy_ppf_grid() -> list[tuple[float, float, float]]:
    # The gamma_ppf probabilities, the doubles next to 1/2 (where the quantile is
    # mu + b tan(pi d) with d tiny) and p = 1/8 and 7/8 (tan = -+(1 + sqrt 2), so
    # with the last pair b tan overflows although the quantile at 7/8 is finite).
    ps = sorted({p for _, p in _gamma_ppf_grid()} | {0.5 - 2.0**-54, 0.5 + 2.0**-53, 0.125, 0.875})
    return [(mu, b, p) for mu, b in _CAUCHY_PARAMETERS for p in ps]


def _cauchy_ppf_tags(mu: float, b: float, p: float) -> list[str]:
    # The quantile is -inf at p = 0 and +inf at p = 1.
    return [POLE] if p in (0.0, 1.0) else []


def _mp_cauchy_ppf(mu: mpmath.mpf, b: mpmath.mpf, p: mpmath.mpf) -> mpmath.mpf:
    """x = mu + b tan(pi (p - 1/2)) = mu - b cospi(p) / sinpi(p): no subtraction from p
    (mpmath reduces the arguments of sinpi and cospi exactly, so both are accurate
    next to 0 and 1, and cospi(1/2) is exactly 0)."""
    with mpmath.extraprec(60):
        return mu - b * mpmath.cospi(p) / mpmath.sinpi(p)


def cauchy_ppf_cancellation(mu: float, b: float, p: float) -> mpmath.mpf:
    """(|mu| + |b T|) / |mu + b T| with b T the quantile's tangent part: the ulps
    that adding mu to a rounded b T can cost."""
    m = mpmath.mpf(mu)
    x = _mp_cauchy_ppf(m, mpmath.mpf(b), mpmath.mpf(p))
    return (abs(m) + abs(x - m)) / abs(x)


_CAUCHY_PARAMETERS_DESCRIPTION = (
    "(mu, b) in {(0, 1), (0, 2^-500), (0, 2^500), (-10, 1/4), (100, 8), (-2^1023, 2^1023)}"
)
_CAUCHY_X_DESCRIPTION = (
    f"{_CAUCHY_PARAMETERS_DESCRIPTION} x x = mu + b z for z = -40..40 step 1/4, "
    "z = +-{50, 100, 1e3, 1e4, 1e5, 1e8, 1e10, 1e15, 1e16, 1e17, 1e20, 1e50, 1e100, 1e300, "
    "1e305, 1e308} and z = +-2^-30, +-2^-60, kept where x is an exact, finite double that is "
    "0 or normal (so z = (x - mu) / b is exact)"
)

CAUCHY_CDF = Spec(
    name="cauchy_cdf",
    description=(
        "Cauchy distribution cumulative distribution function 1/2 + atan(z) / pi, "
        "z = (x - mu) / b (location mu, scale b)"
    ),
    inputs=("mu", "b", "x"),
    tolerance=1e-13,
    tolerance_reason=(
        "x, mu and b are exact doubles, b is a power of two and x - mu = b z with z a double, "
        "so z is exact; F's condition number in z, |z F'(z) / F(z)|, is at most 1, so a careful "
        "method (acot(-z) / pi for z < 0, 1 - acot(z) / pi for z >= 0) is within a few ulps. "
        "1e-13 as for the other functions; results below 2.2e-308 are judged relative to that "
        "number (conventions)"
    ),
    grid_description=(
        f"{_CAUCHY_X_DESCRIPTION}; F is about 1 / (pi |z|) in the lower tail (subnormal from "
        "about z = -1.4e307) and rounds to 1 above about z = 5.7e15"
    ),
    grid=_cauchy_x_grid,
    mpmath_fn=_mp_cauchy_cdf,
    scipy_name="scipy.stats.cauchy.cdf",
    scipy_fn=lambda mu, b, x: st.cauchy.cdf(x, loc=mu, scale=b),
)

CAUCHY_SF = Spec(
    name="cauchy_sf",
    description=(
        "Cauchy distribution survival function 1/2 - atan(z) / pi, z = (x - mu) / b "
        "(location mu, scale b)"
    ),
    inputs=("mu", "b", "x"),
    tolerance=1e-13,
    tolerance_reason=(
        "the mirror image of cauchy_cdf (Q(x) = F(2 mu - x)), with the same exact z and the "
        "same conditioning. 1e-13 as for the other functions; results below 2.2e-308 are "
        "judged relative to that number (conventions)"
    ),
    grid_description=(
        f"the cauchy_cdf grid: {_CAUCHY_X_DESCRIPTION}; Q rounds to 1 below about "
        "z = -5.7e15 and is about 1 / (pi z) in the upper tail (subnormal from about "
        "z = 1.4e307)"
    ),
    grid=_cauchy_x_grid,
    mpmath_fn=_mp_cauchy_sf,
    scipy_name="scipy.stats.cauchy.sf",
    scipy_fn=lambda mu, b, x: st.cauchy.sf(x, loc=mu, scale=b),
)

CAUCHY_PPF = Spec(
    name="cauchy_ppf",
    description="Cauchy distribution quantile function mu + b tan(pi (p - 1/2))",
    inputs=("mu", "b", "p"),
    tolerance=1e-13,
    tolerance_reason=(
        "p is an exact double; a careful method forms T = tan(pi (p - 1/2)) within a few ulps "
        "(tan(pi d) with d = p - 1/2 exact (Sterbenz) for 1/4 <= p <= 3/4, -cot(pi p) below "
        "and cot(pi (1 - p)) above, 1 - p exact), and exactly -1, 0 and 1 at p = 1/4, 1/2 and "
        "3/4; then mu + b T costs (|mu| + |b T|) / |mu + b T| ulps, at most about 8.8 on this "
        "grid where the quantile is not 0 (mu = -10, b = 1/4, p = 0.99; tested), 1e-15, and "
        "nothing where it is 0 (mu = -b, p = 3/4: T = 1 exactly). 1e-13 as for the other "
        "quantiles"
    ),
    grid_description=(
        f"{_CAUCHY_PARAMETERS_DESCRIPTION} x the gamma_ppf probabilities (p = 0, 5e-324, "
        "1e-300, 1e-100, 1e-50, 1e-20, 1e-10, 1e-5, 1e-3, 0.01, 0.05, 0.1, 0.25, 0.4, "
        "1/2 - 1e-10, 1/2, 1/2 + 1e-10, 0.6, 0.75, 0.9, 0.95, 0.99, 0.999, 1 - 1e-5, "
        "1 - 1e-10, 1 - 1e-15 and 1), the doubles next to 1/2 (1/2 - 2^-54, 1/2 + 2^-53) and "
        "p = 1/8, 7/8; p = 0 and 1 are tagged pole (-inf and +inf), quantiles beyond the "
        "largest double are tagged overflow"
    ),
    grid=_cauchy_ppf_grid,
    mpmath_fn=_mp_cauchy_ppf,
    scipy_name="scipy.stats.cauchy.ppf",
    scipy_fn=lambda mu, b, p: st.cauchy.ppf(p, loc=mu, scale=b),
    input_tags=_cauchy_ppf_tags,
)

# --- Levy distribution (location mu, scale c) -----------------------------------

# F(x) = erfc(sqrt(c / (2 (x - mu)))) for x > mu and 0 otherwise. The Gumbel
# pairs, for the same reasons: scales are powers of two and every grid x is
# mu + c t exactly, so t = (x - mu) / c is exact; the last pair puts x - mu
# above the largest double although t is only 2 to 2.75.
_LEVY_PARAMETERS = _GUMBEL_PARAMETERS
# t: below and at the start of the support (F = 0, Q = 1); next to it, where F is
# erfc(s) with s = 1 / sqrt(2 t) large (F is subnormal from about t = 7.1e-4 and 0
# below about t = 6.7e-4); the bulk in steps of 1/4096, 1/64 and 1/4; the heavy
# upper tail, where Q is about sqrt(2 / (pi t)), out to t = 2^1523, which only the
# scale 2^-500 reaches with a finite x (from t = 2^1022, 1 / (2 t) is below the
# smallest normal double and, unless t is a power of two, loses bits; from
# t = 2^1075 it is below every double).
_LEVY_T = tuple(
    sorted(
        {mpmath.mpf(t) for t in (-1.0, -(2.0**-30), 0.0, 2.0**-60, 2.0**-30, 1e-10, 1e-5)}
        | {mpmath.mpf(j) / 65536 for j in range(40, 64)}
        | {mpmath.mpf(j) / 4096 for j in range(4, 64)}
        | {mpmath.mpf(j) / 64 for j in range(1, 64)}
        | {mpmath.mpf(j) / 4 for j in range(4, 161)}
        | {mpmath.mpf(t) for t in (50.0, 100.0, 1e3, 1e4, 1e5, 1e8, 1e10, 1e15, 1e16, 1e17,
                                   1e20, 1e50, 1e100, 1e300, 1e305, 1e308)}
        | {3 * mpmath.mpf(2) ** k for k in (1030, 1050, 1070)}
        | {mpmath.mpf(2) ** k for k in (1100, 1200, 1500, 1523)}
    )
)  # fmt: skip


def _levy_x_grid() -> list[tuple[float, float, float]]:
    # x = mu + c t, kept where it is an exact, finite double that is 0 or normal.
    points = []
    for mu, c in _LEVY_PARAMETERS:
        for t in _LEVY_T:
            # 2200 bits hold mu + c t exactly for every value on this grid.
            with mpmath.workprec(2200):
                exact = mpmath.mpf(mu) + mpmath.mpf(c) * t
                if abs(exact) >= mpmath.mpf(2) ** 1024:
                    continue
                x = float(exact)
                if mpmath.mpf(x) == exact and (x == 0 or abs(x) >= 2.0**-1022):
                    points.append((mu, c, x))
    return sorted(points)


def _levy_s(mu: mpmath.mpf, c: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    # s = sqrt(c / (2 (x - mu))) for x > mu, with 60 extra bits.
    with mpmath.extraprec(60):
        return mpmath.sqrt(c / (2 * (x - mu)))


def _mp_levy_cdf(mu: mpmath.mpf, c: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    """F(x) = erfc(s) with s = sqrt(c / (2 (x - mu))) for x > mu, and 0 for x <= mu
    (_mp_erfc: mpmath's erfc beyond s = 1e6 overflows internally)."""
    if x <= mu:
        return mpmath.mpf(0)
    with mpmath.extraprec(60):
        return _mp_erfc(_levy_s(mu, c, x))


def _mp_levy_sf(mu: mpmath.mpf, c: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    """Q(x) = erf(s) for x > mu (mpmath's erf keeps full relative precision for tiny
    s), and 1 for x <= mu."""
    if x <= mu:
        return mpmath.mpf(1)
    with mpmath.extraprec(60):
        return mpmath.erf(_levy_s(mu, c, x))


def levy_cdf_condition_in_u(mu: float, c: float, x: float) -> mpmath.mpf:
    """|u dF/du / F| at u = c / (2 (x - mu)): F = erfc(sqrt u), so this is
    sqrt(u) e^-u / (sqrt(pi) erfc(sqrt u)), about u + 1/2 for large u."""
    s = _levy_s(*(mpmath.mpf(v) for v in (mu, c, x)))
    return s * mpmath.exp(-(s**2)) / (mpmath.sqrt(mpmath.pi) * _mp_erfc(s))


def levy_sf_condition_in_u(mu: float, c: float, x: float) -> mpmath.mpf:
    """|u dQ/du / Q| at u = c / (2 (x - mu)): Q = erf(sqrt u), so this is
    sqrt(u) e^-u / (sqrt(pi) erf(sqrt u)), at most 1/2 (its limit as u -> 0)."""
    s = _levy_s(*(mpmath.mpf(v) for v in (mu, c, x)))
    return s * mpmath.exp(-(s**2)) / (mpmath.sqrt(mpmath.pi) * mpmath.erf(s))


def _levy_ppf_grid() -> list[tuple[float, float, float]]:
    # The gamma_ppf probabilities and the doubles next to 1/2 and 1.
    ps = sorted({p for _, p in _gamma_ppf_grid()} | {0.5 - 2.0**-54, 0.5 + 2.0**-53, 1 - 2.0**-53})
    return [(mu, c, p) for mu, c in _LEVY_PARAMETERS for p in ps]


def _levy_ppf_tags(mu: float, c: float, p: float) -> list[str]:
    # The quantile is +inf at p = 1. At p = 0 it is mu, the start of the support:
    # a finite value, so not a pole.
    return [POLE] if p == 1.0 else []


def _mp_levy_ppf(mu: mpmath.mpf, c: mpmath.mpf, p: mpmath.mpf) -> mpmath.mpf:
    """x = mu + c / (2 erfc^-1(p)^2) = mu + c / z^2 with z = Phi^-1(p / 2), as
    erfc^-1(p) = -z / sqrt(2) (p / 2 is exact in mpmath); x = mu at p = 0."""
    if p == 0:
        return mpmath.mpf(mu)
    with mpmath.extraprec(60):
        return mu + c / _mp_norm_ppf(p / 2) ** 2


def levy_ppf_cancellation(mu: float, c: float, p: float) -> mpmath.mpf:
    """(|mu| + |c / z^2|) / |mu + c / z^2|: the ulps that adding mu to a rounded
    c / z^2 can cost."""
    m = mpmath.mpf(mu)
    x = _mp_levy_ppf(m, mpmath.mpf(c), mpmath.mpf(p))
    return (abs(m) + abs(x - m)) / abs(x)


_LEVY_PARAMETERS_DESCRIPTION = (
    "(mu, c) in {(0, 1), (0, 2^-500), (0, 2^500), (-10, 1/4), (100, 8), (-2^1023, 2^1023)}"
)
_LEVY_X_DESCRIPTION = (
    f"{_LEVY_PARAMETERS_DESCRIPTION} x x = mu + c t for t in {{-1, -2^-30, 0, 2^-60, 2^-30, "
    "1e-10, 1e-5}, t = j / 65536 for j = 40..63, j / 4096 for j = 4..63, j / 64 for "
    "j = 1..63, j / 4 for j = 4..160, t in {50, 100, 1e3, 1e4, 1e5, 1e8, 1e10, 1e15, 1e16, "
    "1e17, 1e20, 1e50, 1e100, 1e300, 1e305, 1e308}, t = 3 2^1030, 3 2^1050, 3 2^1070 and "
    "t = 2^1100, 2^1200, 2^1500, 2^1523, "
    "kept where x is an exact, finite double that is 0 or normal (so t = (x - mu) / c is "
    "exact)"
)

LEVY_CDF = Spec(
    name="levy_cdf",
    description=(
        "Levy distribution cumulative distribution function erfc(sqrt(c / (2 (x - mu)))) "
        "(location mu, scale c)"
    ),
    inputs=("mu", "c", "x"),
    tolerance=1e-13,
    tolerance_reason=(
        "x, mu and c are exact doubles, c is a power of two and x - mu = c t with t exact on "
        "this grid. F = erfc(sqrt u) with u = c / (2 (x - mu)) has condition number about "
        "u + 1/2 in u, at most 698 at a normal result on this grid (tested), so rounding u "
        "once costs up to 7.8e-14 there (as for gumbel_cdf); a careful method then forms "
        "exp(-u) erfcx(sqrt u), which costs a few ulps more (the square root inside erfc "
        "would double the loss). 1e-13 as for the other functions; results below 2.2e-308 "
        "are judged relative to that number (conventions)"
    ),
    grid_description=(
        f"{_LEVY_X_DESCRIPTION}; F is 0 for t <= 0, subnormal from about t = 7.1e-4, 0 again "
        "(underflow) below about t = 6.7e-4, and about 1 - sqrt(2 / (pi t)) in the upper tail"
    ),
    grid=_levy_x_grid,
    mpmath_fn=_mp_levy_cdf,
    scipy_name="scipy.stats.levy.cdf",
    scipy_fn=lambda mu, c, x: st.levy.cdf(x, loc=mu, scale=c),
)

LEVY_SF = Spec(
    name="levy_sf",
    description=(
        "Levy distribution survival function erf(sqrt(c / (2 (x - mu)))) (location mu, scale c)"
    ),
    inputs=("mu", "c", "x"),
    tolerance=1e-13,
    tolerance_reason=(
        "t = (x - mu) / c is exact on this grid (see levy_cdf). Q = erf(sqrt u) with "
        "u = c / (2 (x - mu)) has condition number at most 1/2 in u, so rounding u and the erf "
        "cost a few ulps; where u is below the smallest normal double (t = 1e308, and "
        "t >= 3 2^1030 with scale 2^-500) a careful method forms sqrt(c / 2) / sqrt(x - mu) "
        "instead. 1e-13 as "
        "for the other functions; results below 2.2e-308 are judged relative to that number "
        "(conventions)"
    ),
    grid_description=(
        f"the levy_cdf grid: {_LEVY_X_DESCRIPTION}; Q is 1 for t <= 0, rounds to 1 below about "
        "t = 0.014 and is about sqrt(2 / (pi t)) in the upper tail (down to 4.7e-230 at "
        "t = 2^1523)"
    ),
    grid=_levy_x_grid,
    mpmath_fn=_mp_levy_sf,
    scipy_name="scipy.stats.levy.sf",
    scipy_fn=lambda mu, c, x: st.levy.sf(x, loc=mu, scale=c),
)

LEVY_PPF = Spec(
    name="levy_ppf",
    description="Levy distribution quantile function mu + c / (2 erfc^-1(p)^2)",
    inputs=("mu", "c", "p"),
    tolerance=1e-13,
    tolerance_reason=(
        "p is an exact double; a careful method forms erfc^-1(p) within a few ulps (Boost's "
        "erf_inv reaches about 1e-16; 1 - p is exact for p >= 1/2), then c / (2 y^2) costs a "
        "few ulps more and mu + c / (2 y^2) costs (|mu| + |c / (2 y^2)|) / |x| ulps, at most "
        "about 7.2 on this grid (tested), 8e-16; it is exactly mu at p = 0. 1e-13 as for the "
        "other quantiles"
    ),
    grid_description=(
        f"{_LEVY_PARAMETERS_DESCRIPTION} x the gamma_ppf probabilities (p = 0, 5e-324, "
        "1e-300, 1e-100, 1e-50, 1e-20, 1e-10, 1e-5, 1e-3, 0.01, 0.05, 0.1, 0.25, 0.4, "
        "1/2 - 1e-10, 1/2, 1/2 + 1e-10, 0.6, 0.75, 0.9, 0.95, 0.99, 0.999, 1 - 1e-5, "
        "1 - 1e-10, 1 - 1e-15 and 1) and the doubles next to 1/2 (1/2 - 2^-54, 1/2 + 2^-53) "
        "and 1 (1 - 2^-53); the quantile is mu at p = 0, p = 1 is tagged pole (+inf), "
        "quantiles beyond the largest double are tagged overflow"
    ),
    grid=_levy_ppf_grid,
    mpmath_fn=_mp_levy_ppf,
    scipy_name="scipy.stats.levy.ppf",
    scipy_fn=lambda mu, c, p: st.levy.ppf(p, loc=mu, scale=c),
    input_tags=_levy_ppf_tags,
)

# --- Poisson distribution (rate lambda) -----------------------------------------

# pmf(k) = lambda^k e^-lambda / k!, F(k) = Q(k + 1, lambda) and
# S(k) = 1 - F(k) = P(k + 1, lambda) (DLMF 8.4.10), so the cdf and sf use the
# gamma distribution's routes. Rates from far below the smallest pmf step
# (1e-300) to 1e8, the shapes of gamma_cdf and gammainc_large.
_POISSON_LAMBDA = (1e-300, 1e-100, 1e-10, 1e-3, 0.1, 0.5, 1.0, 1.5, 2.5, 5.0, 10.0, 20.0,
                   50.0, 100.0, 500.0, 1e3, 1e4, 1e5, 1e6, 1e8)  # fmt: skip
# Counts: small ones, 170 and 171 (the largest factorial below the largest
# double and the first above it), decades to 1e18 (beyond 2^53), plus the bulk
# k = floor(lambda + j sqrt(lambda)) below.
_POISSON_K = (0.0, 1.0, 2.0, 3.0, 5.0, 10.0, 20.0, 50.0, 100.0, 170.0, 171.0, 200.0, 500.0,
              1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e10, 1e15, 1e18)  # fmt: skip
_POISSON_J = (-30, -10, -3, -1, 0, 1, 3, 10, 30)


def _poisson_k_grid() -> list[tuple[float, float]]:
    points = set()
    for lam in _POISSON_LAMBDA:
        points.update((lam, k) for k in _POISSON_K)
        for j in _POISSON_J:
            k = math.floor(lam + j * math.sqrt(lam))
            if k >= 0:
                points.add((lam, float(k)))
    return sorted(points)


def _mp_poisson_logpmf(lam: mpmath.mpf, k: mpmath.mpf) -> mpmath.mpf:
    """log pmf(k) = k log(lambda) - lambda - log(k!).

    Near the mode the terms reach 1.9e9 (lambda = 1e8) and cancel to about
    -10; elsewhere the result is the size of the largest term. 100 extra bits
    keep far more than the working precision in either case.
    """
    with mpmath.extraprec(100):
        if k == 0:
            return -lam
        return k * mpmath.log(lam) - lam - mpmath.loggamma(k + 1)


def _mp_poisson_pmf(lam: mpmath.mpf, k: mpmath.mpf) -> mpmath.mpf:
    with mpmath.extraprec(100):
        return mpmath.exp(_mp_poisson_logpmf(lam, k))


def _mp_poisson_cdf(lam: mpmath.mpf, k: mpmath.mpf) -> mpmath.mpf:
    """F(k) = P(X <= k) = Q(k + 1, lambda), the gamma sf at lambda with shape k + 1."""
    return _mp_gamma_sf(k + 1, lam)


def _mp_poisson_sf(lam: mpmath.mpf, k: mpmath.mpf) -> mpmath.mpf:
    """S(k) = P(X > k) = P(k + 1, lambda), the gamma cdf at lambda with shape k + 1."""
    return _mp_gamma_cdf(k + 1, lam)


# The quantile is the smallest k with F(k) >= p. Every grid p must lie at least
# this far (relative to q, the tail probability used) from the tail values on
# either side of its quantile, so that a method whose tail probabilities are
# within the cdf/sf tolerance finds exactly that k.
POISSON_PPF_MARGIN = mpmath.mpf(10) ** -9


def _poisson_ppf_grid() -> list[tuple[float, float]]:
    # The gamma_ppf probabilities, p = 1 included: its quantile is +inf (the
    # support has no largest count), tagged pole. A finite result there is
    # crate wrong under the existing rule (owner, 2026-12-01).
    ps = sorted({p for _, p in _gamma_ppf_grid()})
    return [(lam, p) for lam in _POISSON_LAMBDA for p in ps]


def _poisson_ppf_tags(lam: float, p: float) -> list[str]:
    # The quantile is +inf at p = 1 for every rate.
    return [POLE] if p == 1.0 else []


def _poisson_ppf_start(lam: mpmath.mpf, q: mpmath.mpf, lower: bool) -> int:
    """A starting count near the quantile: the normal approximation with the
    Cornish-Fisher skewness term, z from A&S 26.2.23 (only a start; the
    search below finds the exact k from any start)."""
    with mpmath.workdps(15):
        t = mpmath.sqrt(-2 * mpmath.log(q))
        z = t - (2.515517 + 0.802853 * t + 0.010328 * t**2) / (
            1 + 1.432788 * t + 0.189269 * t**2 + 0.001308 * t**3
        )
        z = -z if lower else z
        guess = lam + z * mpmath.sqrt(lam) + (z * z - 1) / 6
        return max(0, int(mpmath.floor(guess)))


def poisson_ppf_bracket(
    lam: mpmath.mpf, p: mpmath.mpf
) -> tuple[int, mpmath.mpf, mpmath.mpf, mpmath.mpf]:
    """(k, q, tail(k), tail(k - 1)) for the quantile k = min{k : F(k) >= p}, 0 < p < 1.

    For p <= 1/2 the tail is the cdf F and q = p (F(k - 1) < q <= F(k)); for
    p > 1/2 it is the sf S and q = 1 - p, exact for a double p (S(k) <= q <
    S(k - 1)), the same condition since S = 1 - F. tail(-1) is 0 (cdf) or 1
    (sf). One tail value comes from the gamma routes at a count on the far side
    of the quantile; the walk from there adds pmf terms (pmf(k + 1) = pmf(k)
    lambda / (k + 1)), so every step adds positive numbers and nothing cancels.
    """
    lower = p <= mpmath.mpf(1) / 2
    q = p if lower else 1 - p
    with mpmath.extradps(20):
        start = _poisson_ppf_start(lam, q, lower)
        step = max(1, int(mpmath.sqrt(lam) / 10))
        if lower:
            # Find k0 with F(k0) < q (or F(0) >= q), then walk up.
            k = start
            while True:
                tail = _mp_poisson_cdf(lam, mpmath.mpf(k))
                if tail < q or k == 0:
                    break
                k = max(0, k - step)
                step *= 2
            if tail >= q:
                return 0, q, tail, mpmath.mpf(0)
            pmf = _mp_poisson_pmf(lam, mpmath.mpf(k))
            while True:
                previous = tail
                pmf = pmf * lam / (k + 1)
                k += 1
                tail = tail + pmf
                if tail >= q:
                    return k, q, tail, previous
        # Find k0 with S(k0) <= q, then walk down while S(k - 1) <= q.
        k = start
        while True:
            tail = _mp_poisson_sf(lam, mpmath.mpf(k))
            if tail <= q:
                break
            k += step
            step *= 2
        pmf = _mp_poisson_pmf(lam, mpmath.mpf(k))
        while True:
            if k == 0:
                return 0, q, tail, mpmath.mpf(1)
            above = tail + pmf  # S(k - 1) = S(k) + pmf(k)
            if above > q:
                return k, q, tail, above
            tail = above
            pmf = pmf * k / lam
            k -= 1


def _mp_poisson_ppf(lam: mpmath.mpf, p: mpmath.mpf) -> mpmath.mpf:
    """The smallest k >= 0 with F(k) >= p (0 at p = 0). Refuses a grid point
    closer than POISSON_PPF_MARGIN to a step of the cdf."""
    if p == 0:
        return mpmath.mpf(0)
    if p == 1:
        raise ValueError(f"poisson_ppf({lam}, 1): +inf, tagged pole")
    k, q, here, before = poisson_ppf_bracket(lam, p)
    for tail in (here, before):
        if abs(tail - q) < POISSON_PPF_MARGIN * q:
            raise ArithmeticError(f"poisson_ppf({lam}, {p}): p is within the margin of a step")
    return mpmath.mpf(k)


_POISSON_LAMBDA_DESCRIPTION = (
    "lambda in {1e-300, 1e-100, 1e-10, 1e-3, 0.1, 0.5, 1, 1.5, 2.5, 5, 10, 20, 50, 100, 500, "
    "1e3, 1e4, 1e5, 1e6, 1e8}"
)
_POISSON_K_DESCRIPTION = (
    f"{_POISSON_LAMBDA_DESCRIPTION} x k in {{0, 1, 2, 3, 5, 10, 20, 50, 100, 170, 171, 200, "
    "500, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e10, 1e15, 1e18}, plus k = floor(lambda + j "
    "sqrt(lambda)) for j in {-30, -10, -3, -1, 0, 1, 3, 10, 30} where not negative"
)

POISSON_PMF = Spec(
    name="poisson_pmf",
    description="Poisson distribution probability mass function lambda^k e^-lambda / k! (rate lambda)",
    inputs=("lambda", "k"),
    tolerance=2e-13,
    tolerance_reason=(
        "lambda and k are exact. A careful method forms log pmf to within a few ulps of itself "
        "(Loader's saddle-point form, k log(k / lambda) + lambda - k computed without "
        "cancellation, e.g. with log1pmx as in Boost's gamma_p_derivative) and exponentiates it, so "
        "the relative error is about |log pmf| 2^-53: at most 7.9e-14 at a normal result "
        "(|log pmf| <= 708.4; tested). 2e-13 as for the quantiles set from |log x|. The naive "
        "sum k log(lambda) - lambda - log(k!) loses about its largest term times 2^-53 (1.9e9 "
        "at lambda = 1e8). Results below 2.2e-308 are judged relative to that number "
        "(conventions)"
    ),
    grid_description=_POISSON_K_DESCRIPTION,
    grid=_poisson_k_grid,
    mpmath_fn=_mp_poisson_pmf,
    scipy_name="scipy.stats.poisson.pmf",
    scipy_fn=lambda lam, k: st.poisson.pmf(k, lam),
)

POISSON_LOGPMF = Spec(
    name="poisson_logpmf",
    description=(
        "Poisson distribution log probability mass function k log(lambda) - lambda - log(k!) "
        "(rate lambda)"
    ),
    inputs=("lambda", "k"),
    tolerance=1e-13,
    tolerance_reason=(
        "lambda and k are exact. A careful method (Loader's saddle-point form: -log(2 pi k) / 2 "
        "minus Stirling's remainder minus the deviance k log(k / lambda) + lambda - k, each "
        "formed without cancellation) is within a few ulps; at k = 0 the value is -lambda "
        "exactly. The value is never near 0 except -lambda at k = 0 (|log pmf| >= 1 - log 2 "
        "for k >= 1). 1e-13 as for the other functions"
    ),
    grid_description=_POISSON_K_DESCRIPTION,
    grid=_poisson_k_grid,
    mpmath_fn=_mp_poisson_logpmf,
    scipy_name="scipy.stats.poisson.logpmf",
    scipy_fn=lambda lam, k: st.poisson.logpmf(k, lam),
)

POISSON_CDF = Spec(
    name="poisson_cdf",
    description="Poisson distribution cumulative distribution function F(k) = Q(k + 1, lambda)",
    inputs=("lambda", "k"),
    tolerance=5e-13,
    tolerance_reason=(
        "F(k) = Q(k + 1, lambda), the regularized upper incomplete gamma function (DLMF 8.4.10), "
        "so it gets the gammainc and gamma_sf tolerance, 5e-13 (tightened from 1e-12 by the "
        "owner on 2026-12-11, docs/tolerance-proposal.md). lambda and k + 1 are exact (k + 1 "
        "rounds only for k = 1e18, where F is 1 and S is 0 to far beyond double precision), so "
        "no input rounding is involved; the patched puruspe in fixes/puruspe is within 1.1e-13 "
        "here, SciPy within 2.8e-13 except 1 point. Results below 2.2e-308 are judged relative "
        "to that number (conventions)"
    ),
    grid_description=_POISSON_K_DESCRIPTION,
    grid=_poisson_k_grid,
    mpmath_fn=_mp_poisson_cdf,
    scipy_name="scipy.stats.poisson.cdf",
    scipy_fn=lambda lam, k: st.poisson.cdf(k, lam),
)

POISSON_SF = Spec(
    name="poisson_sf",
    description="Poisson distribution survival function S(k) = P(X > k) = P(k + 1, lambda)",
    inputs=("lambda", "k"),
    tolerance=5e-13,
    tolerance_reason=(
        "S(k) = P(k + 1, lambda), the regularized lower incomplete gamma function, with "
        "poisson_cdf's tolerance for the same reasons (the gammainc and gamma_cdf tolerance, "
        "tightened from 1e-12 by the owner on 2026-12-11). The patched puruspe in fixes/puruspe "
        "is within 1.2e-13 here; SciPy is within 4.1e-13 except 7.3e-13 and 8.8e-13 far in the "
        "upper tail (lambda = 500, k = 1000 and lambda = 1000, k = 1948) and 4 points beyond "
        "1e-12. Results below 2.2e-308 are judged relative to that number (conventions)"
    ),
    grid_description=f"the poisson_cdf grid: {_POISSON_K_DESCRIPTION}",
    grid=_poisson_k_grid,
    mpmath_fn=_mp_poisson_sf,
    scipy_name="scipy.stats.poisson.sf",
    scipy_fn=lambda lam, k: st.poisson.sf(k, lam),
)

POISSON_PPF = Spec(
    name="poisson_ppf",
    description="Poisson distribution quantile function: the smallest k >= 0 with F(k) >= p",
    inputs=("lambda", "p"),
    tolerance=0.0,
    tolerance_reason=(
        "The quantile is a whole number, so the answer is exact or wrong by at least 1. Every "
        "grid p is at least 1e-9 (relative to q = p for p <= 1/2, q = 1 - p above, exact for a "
        "double p) away from the tail probabilities F(k - 1), F(k) (or S(k), S(k - 1)) on either "
        "side of its quantile; the generator refuses a point closer than that. So a method that "
        "compares tail probabilities within the cdf/sf tolerance (1e-12) of the truth with q, "
        "using the sf in the upper half, finds exactly this k. At p = 1 the quantile is +inf: "
        "tagged pole"
    ),
    grid_description=(
        f"{_POISSON_LAMBDA_DESCRIPTION} x the gamma_ppf probabilities (p = 0, 5e-324, 1e-300, "
        "1e-100, 1e-50, 1e-20, 1e-10, 1e-5, 1e-3, 0.01, 0.05, 0.1, 0.25, 0.4, 1/2 - 1e-10, 1/2, "
        "1/2 + 1e-10, 0.6, 0.75, 0.9, 0.95, 0.99, 0.999, 1 - 1e-5, 1 - 1e-10, 1 - 1e-15 and 1). "
        "The quantile is 0 at p = 0. At p = 1 it is +inf, tagged pole: a finite integer there "
        "(statrs returns u64::MAX) is crate wrong (owner, 2026-12-01)"
    ),
    grid=_poisson_ppf_grid,
    mpmath_fn=_mp_poisson_ppf,
    scipy_name="scipy.stats.poisson.ppf",
    scipy_fn=lambda lam, p: st.poisson.ppf(p, lam),
    input_tags=_poisson_ppf_tags,
)

# --- Binomial distribution (n trials, success probability p) -------------------

# pmf(k) = C(n, k) p^k (1 - p)^(n - k) for 0 <= k <= n. The tails are regularized
# incomplete beta functions (A&S 26.5.24): S(k) = P(X > k) = I_p(k + 1, n - k)
# and F(k) = 1 - S(k) for k < n; F(n) = 1, S(n) = 0. Both use the beta_cdf and
# beta_sf routes at x = p with 1 - p exact, so neither tail forms 1 minus a
# number near 1. Trials up to 1e8 (as Poisson's rates); success probabilities
# at both ends of [0, 1], including the degenerate p = 0 and 1 and the doubles
# 1e-300, 1e-20 and 1 - 1e-10 next to them.
_BINOM_N = (1.0, 2.0, 5.0, 20.0, 100.0, 170.0, 171.0, 1e3, 1e4, 1e6, 1e8)
_BINOM_P = (0.0, 1e-300, 1e-20, 1e-10, 1e-3, 0.1, 0.5, 0.9, 0.999, 1 - 1e-10, 1.0)
# Counts: small ones, decades, n - 1 and n, plus the bulk
# k = floor(n p + j sqrt(n p (1 - p))) below, all within 0..n.
_BINOM_K = (0.0, 1.0, 2.0, 3.0, 5.0, 10.0, 50.0, 100.0, 1e3, 1e4, 1e6)
_BINOM_J = (-10, -3, -1, 0, 1, 3, 10)


def _binom_k_grid() -> list[tuple[float, float, float]]:
    points = set()
    for n in _BINOM_N:
        for p in _BINOM_P:
            ks = {k for k in _BINOM_K if k <= n} | {n - 1, n}
            mean, sd = n * p, math.sqrt(n * p * (1 - p))
            ks |= {float(math.floor(mean + j * sd)) for j in _BINOM_J}
            points.update((n, p, k) for k in ks if 0 <= k <= n)
    return sorted(points)


def _binom_logpmf_tags(n: float, p: float, k: float) -> list[str]:
    # At p = 0 or 1 all the mass is at k = n p, so log pmf is log 0 = -inf at
    # every other k: a pole of the logarithm, as erfinv at p = +-1.
    return [POLE] if p in (0.0, 1.0) and k != n * p else []


def _mp_binom_logpmf(n: mpmath.mpf, p: mpmath.mpf, k: mpmath.mpf) -> mpmath.mpf:
    """log pmf(k) = log C(n, k) + k log(p) + (n - k) log(1 - p), 1 - p exact.

    The log-binomial coefficient reaches 6.9e7 (n = 1e8, k = n / 2) and the
    sum cancels to about -10 near the mode; 100 extra bits keep far more than
    the working precision. At p = 0 or 1 all the mass is at k = n p, where
    log pmf = log 1 = 0 (the other counts are tagged pole).
    """
    if p == 0 or p == 1:
        if k != n * p:
            raise ValueError(f"binom_logpmf({n}, {p}, {k}): log 0, tagged pole")
        return mpmath.mpf(0)
    with mpmath.extraprec(100):
        q = mpmath.fsub(1, p, exact=True)
        log_choose = mpmath.loggamma(n + 1) - mpmath.loggamma(k + 1) - mpmath.loggamma(n - k + 1)
        return log_choose + k * mpmath.log(p) + (n - k) * mpmath.log(q)


def _mp_binom_pmf(n: mpmath.mpf, p: mpmath.mpf, k: mpmath.mpf) -> mpmath.mpf:
    if p == 0 or p == 1:
        return mpmath.mpf(1) if k == n * p else mpmath.mpf(0)
    with mpmath.extraprec(100):
        return mpmath.exp(_mp_binom_logpmf(n, p, k))


def _mp_binom_cdf(n: mpmath.mpf, p: mpmath.mpf, k: mpmath.mpf) -> mpmath.mpf:
    """F(k) = P(X <= k) = 1 - I_p(k + 1, n - k) (1 at k = n), the beta sf route."""
    if k >= n:
        return mpmath.mpf(1)
    return _mp_beta_sf(k + 1, n - k, p)


def _mp_binom_sf(n: mpmath.mpf, p: mpmath.mpf, k: mpmath.mpf) -> mpmath.mpf:
    """S(k) = P(X > k) = I_p(k + 1, n - k) (0 at k = n), the beta cdf route."""
    if k >= n:
        return mpmath.mpf(0)
    return _mp_beta_cdf(k + 1, n - k, p)


# As for poisson_ppf: every grid q must lie at least this far (relative to the
# tail probability used) from the tail values on either side of its quantile.
BINOM_PPF_MARGIN = POISSON_PPF_MARGIN


def _binom_ppf_start(n: mpmath.mpf, p: mpmath.mpf, t: mpmath.mpf, lower: bool) -> int:
    """A starting count near the quantile: the normal approximation with the
    Cornish-Fisher skewness term (1 - 2p)(z^2 - 1) / 6, z from A&S 26.2.23 at
    the tail probability t (only a start; the search finds the exact k)."""
    with mpmath.workdps(15):
        s = mpmath.sqrt(-2 * mpmath.log(t))
        z = s - (2.515517 + 0.802853 * s + 0.010328 * s**2) / (
            1 + 1.432788 * s + 0.189269 * s**2 + 0.001308 * s**3
        )
        z = -z if lower else z
        guess = n * p + z * mpmath.sqrt(n * p * (1 - p)) + (1 - 2 * p) * (z * z - 1) / 6
        return int(min(n, max(0, mpmath.floor(guess))))


def binom_ppf_bracket(
    n: mpmath.mpf, p: mpmath.mpf, level: mpmath.mpf
) -> tuple[int, mpmath.mpf, mpmath.mpf, mpmath.mpf]:
    """(k, t, tail(k), tail(k - 1)) for the quantile k = min{k : F(k) >= level},
    0 < level < 1 and 0 < p < 1.

    As poisson_ppf_bracket: for level <= 1/2 the tail is the cdf F and
    t = level (F(k - 1) < t <= F(k)); above, the sf S and t = 1 - level, exact
    for a double (S(k) <= t < S(k - 1)). tail(-1) is 0 (cdf) or 1 (sf).
    """
    lower = level <= mpmath.mpf(1) / 2
    return _binom_quantile_bracket(n, p, level if lower else 1 - level, lower)


def binom_isf_bracket(
    n: mpmath.mpf, p: mpmath.mpf, q: mpmath.mpf
) -> tuple[int, mpmath.mpf, mpmath.mpf, mpmath.mpf]:
    """As binom_ppf_bracket for k = min{k : S(k) <= q}, the quantile of the
    level 1 - q, but with q itself as the upper-tail probability for q <= 1/2:
    1 - q would need more than 1074 bits for the smallest q."""
    upper = q <= mpmath.mpf(1) / 2
    return _binom_quantile_bracket(n, p, q if upper else 1 - q, not upper)


def _binom_quantile_bracket(
    n: mpmath.mpf, p: mpmath.mpf, t: mpmath.mpf, lower: bool
) -> tuple[int, mpmath.mpf, mpmath.mpf, mpmath.mpf]:
    """The search of binom_ppf_bracket for a lower (cdf) or upper (sf) tail
    probability t. One tail value comes from the beta routes at a count on the
    far side of the quantile; the walk from there adds pmf terms (pmf(k + 1) =
    pmf(k) (n - k) p / ((k + 1)(1 - p))), so nothing cancels. The support ends
    at n, where F = 1 and S = 0."""
    with mpmath.extradps(20):
        q = mpmath.fsub(1, p, exact=True)
        ratio = p / q
        k = _binom_ppf_start(n, p, t, lower)
        step = max(1, int(mpmath.sqrt(n * p * q) / 10))
        if lower:
            # Find k0 with F(k0) < t (or F(0) >= t), then walk up.
            while True:
                tail = _mp_binom_cdf(n, p, mpmath.mpf(k))
                if tail < t or k == 0:
                    break
                k = max(0, k - step)
                step *= 2
            if tail >= t:
                return 0, t, tail, mpmath.mpf(0)
            pmf = _mp_binom_pmf(n, p, mpmath.mpf(k))
            while True:
                previous = tail
                pmf = pmf * (n - k) * ratio / (k + 1)
                k += 1
                tail = tail + pmf
                if tail >= t:
                    return k, t, tail, previous
        # Find k0 with S(k0) <= t (S(n) = 0 always is), then walk down while
        # S(k - 1) <= t.
        while True:
            tail = _mp_binom_sf(n, p, mpmath.mpf(k))
            if tail <= t:
                break
            k = int(min(n, k + step))
            step *= 2
        pmf = _mp_binom_pmf(n, p, mpmath.mpf(k))
        while True:
            if k == 0:
                return 0, t, tail, mpmath.mpf(1)
            above = tail + pmf  # S(k - 1) = S(k) + pmf(k)
            if above > t:
                return k, t, tail, above
            tail = above
            pmf = pmf * k / ((n - k + 1) * ratio)
            k -= 1


def _binom_ppf_degenerate(n: mpmath.mpf, p: mpmath.mpf, level: mpmath.mpf) -> mpmath.mpf | None:
    """The quantile where no search is needed: 0 at level 0; at level 1 the
    smallest k with F(k) = 1, which is n unless p = 0 (then 0); for p = 0 all
    mass is at 0 and for p = 1 at n."""
    if level == 0 or p == 0:
        return mpmath.mpf(0)
    if level == 1 or p == 1:
        return n
    return None


def binom_ppf_on_step(n: float, p: float, level: float) -> bool:
    """True if level lies within BINOM_PPF_MARGIN of a step of the cdf next to
    its quantile (only possible for 0 < level < 1 and 0 < p < 1)."""
    n_mp, p_mp, level_mp = mpmath.mpf(n), mpmath.mpf(p), mpmath.mpf(level)
    if _binom_ppf_degenerate(n_mp, p_mp, level_mp) is not None:
        return False
    _, t, here, before = binom_ppf_bracket(n_mp, p_mp, level_mp)
    return any(abs(tail - t) < BINOM_PPF_MARGIN * t for tail in (here, before))


def _mp_binom_ppf(n: mpmath.mpf, p: mpmath.mpf, level: mpmath.mpf) -> mpmath.mpf:
    """The smallest k in 0..n with F(k) >= level. Refuses a point closer than
    BINOM_PPF_MARGIN to a step of the cdf."""
    known = _binom_ppf_degenerate(n, p, level)
    if known is not None:
        return known
    k, t, here, before = binom_ppf_bracket(n, p, level)
    for tail in (here, before):
        if abs(tail - t) < BINOM_PPF_MARGIN * t:
            raise ArithmeticError(f"binom_ppf({n}, {p}, {level}): within the margin of a step")
    return mpmath.mpf(k)


_BINOM_PPF_N = (1.0, 5.0, 20.0, 171.0, 1e3, 1e4, 1e6, 1e8)
_BINOM_PPF_P = (0.0, 1e-10, 1e-3, 0.1, 0.5, 0.9, 1 - 1e-10, 1.0)


def _binom_ppf_grid() -> list[tuple[float, float, float]]:
    # The gamma_ppf probabilities, p = 1 included (its quantile is n, or 0 when
    # p = 0). Points within the margin of a step are left out: with few trials
    # and round probabilities, levels such as 0.5 or 0.9 fall on a step (e.g.
    # F(0) = 1/2 for n = 1, p = 1/2), where the quantile depends on the last bit.
    levels = sorted({level for _, level in _gamma_ppf_grid()})
    points = []
    with mpmath.workdps(30):
        for n, p, level in itertools.product(_BINOM_PPF_N, _BINOM_PPF_P, levels):
            if not binom_ppf_on_step(n, p, level):
                points.append((n, p, level))
    return points


def _binom_isf_degenerate(n: mpmath.mpf, p: mpmath.mpf, q: mpmath.mpf) -> mpmath.mpf | None:
    """min{k in 0..n : S(k) <= q} where no search is needed: 0 at q = 1 and for
    p = 0 (S = 0 everywhere); n at q = 0 (S(k) > 0 below n) and for p = 1."""
    if q == 1 or p == 0:
        return mpmath.mpf(0)
    if q == 0 or p == 1:
        return n
    return None


def binom_isf_on_step(n: float, p: float, q: float) -> bool:
    """True if q lies within BINOM_PPF_MARGIN of a step of the sf next to its
    quantile (only possible for 0 < q < 1 and 0 < p < 1)."""
    n_mp, p_mp, q_mp = mpmath.mpf(n), mpmath.mpf(p), mpmath.mpf(q)
    if _binom_isf_degenerate(n_mp, p_mp, q_mp) is not None:
        return False
    _, t, here, before = binom_isf_bracket(n_mp, p_mp, q_mp)
    return any(abs(tail - t) < BINOM_PPF_MARGIN * t for tail in (here, before))


def _mp_binom_isf(n: mpmath.mpf, p: mpmath.mpf, q: mpmath.mpf) -> mpmath.mpf:
    """The smallest k in 0..n with S(k) <= q. Refuses a point closer than
    BINOM_PPF_MARGIN to a step of the sf."""
    known = _binom_isf_degenerate(n, p, q)
    if known is not None:
        return known
    k, t, here, before = binom_isf_bracket(n, p, q)
    for tail in (here, before):
        if abs(tail - t) < BINOM_PPF_MARGIN * t:
            raise ArithmeticError(f"binom_isf({n}, {p}, {q}): within the margin of a step")
    return mpmath.mpf(k)


_BINOM_ISF_N = (1.0, 4.0, 5.0, 20.0, 1e3, 1e6, 1e8)


def _binom_isf_grid() -> list[tuple[float, float, float]]:
    # As for binom_ppf, points within the margin of a step are left out.
    with mpmath.workdps(30):
        return [
            (n, p, q)
            for n, p, q in itertools.product(_BINOM_ISF_N, _BINOM_PPF_P, _ISF_Q)
            if not binom_isf_on_step(n, p, q)
        ]


_BINOM_NP_DESCRIPTION = (
    "n in {1, 2, 5, 20, 100, 170, 171, 1e3, 1e4, 1e6, 1e8} x p in {0, 1e-300, 1e-20, 1e-10, "
    "1e-3, 0.1, 0.5, 0.9, 0.999, the double nearest 1 - 1e-10, 1}"
)
_BINOM_K_DESCRIPTION = (
    f"{_BINOM_NP_DESCRIPTION} x k in {{0, 1, 2, 3, 5, 10, 50, 100, 1e3, 1e4, 1e6}}, n - 1 "
    "and n, plus k = floor(n p + j sqrt(n p (1 - p))) for j in {-10, -3, -1, 0, 1, 3, 10}, "
    "all where 0 <= k <= n"
)

BINOM_PMF = Spec(
    name="binom_pmf",
    description=(
        "Binomial distribution probability mass function C(n, k) p^k (1 - p)^(n - k) "
        "(n trials, success probability p)"
    ),
    inputs=("n", "p", "k"),
    tolerance=2e-13,
    tolerance_reason=(
        "n, p and k are exact. A careful method forms log pmf to within a few ulps of itself "
        "(Loader's saddle-point form for the binomial: Stirling's remainders and the deviances "
        "k log(k / (n p)) - k + n p and its mirror, formed without cancellation, with "
        "log1p(-p) for 1 - p) and exponentiates it, so the relative error is about "
        "|log pmf| 2^-53: at most 7.9e-14 at a normal result (|log pmf| <= 708.4; tested). "
        "2e-13 as for poisson_pmf. The naive sum log C(n, k) + k log(p) + (n - k) log(1 - p) "
        "loses about its largest term times 2^-53, and rounding 1 - p to a double moves the "
        "last term by up to (n - k) 1.1e-16. Results below 2.2e-308 are judged relative to that "
        "number (conventions)"
    ),
    grid_description=_BINOM_K_DESCRIPTION,
    grid=_binom_k_grid,
    mpmath_fn=_mp_binom_pmf,
    scipy_name="scipy.stats.binom.pmf",
    scipy_fn=lambda n, p, k: st.binom.pmf(k, n, p),
)

BINOM_LOGPMF = Spec(
    name="binom_logpmf",
    description=(
        "Binomial distribution log probability mass function log C(n, k) + k log(p) + "
        "(n - k) log(1 - p)"
    ),
    inputs=("n", "p", "k"),
    tolerance=1e-13,
    tolerance_reason=(
        "n, p and k are exact. A careful method (Loader's saddle-point form, as for "
        "binom_pmf) is within a few ulps. The value is near 0 only where the pmf is near 1: "
        "at k = 0 it is n log1p(-p) and at k = n it is n log(p), both formed to within an ulp "
        "from the exact p (log(p) as log1p(p - 1), p - 1 exact); it is -inf off the support "
        "point when p = 0 or 1 (those points are tagged pole). 1e-13 as for the other "
        "functions"
    ),
    grid_description=(
        f"{_BINOM_K_DESCRIPTION}; where p = 0 or 1 every k other than n p is tagged pole "
        "(log pmf = log 0)"
    ),
    grid=_binom_k_grid,
    mpmath_fn=_mp_binom_logpmf,
    scipy_name="scipy.stats.binom.logpmf",
    scipy_fn=lambda n, p, k: st.binom.logpmf(k, n, p),
    input_tags=_binom_logpmf_tags,
)

BINOM_CDF = Spec(
    name="binom_cdf",
    description="Binomial distribution cumulative distribution function F(k) = 1 - I_p(k + 1, n - k)",
    inputs=("n", "p", "k"),
    tolerance=1e-12,
    tolerance_reason=(
        "F(k) = 1 - I_p(k + 1, n - k) (A&S 26.5.24), the complement of the regularized "
        "incomplete beta function, so it gets the betainc and beta_sf tolerance as it stood "
        "before 2026-12-11, 1e-12 (accepted by the owner). It stays at 1e-12 when betainc and "
        "beta_sf go to 5e-13 (docs/tolerance-proposal.md, part 65), for betainc_large's reason: "
        "n reaches 1e8, so the beta parameters reach 5e7, far beyond betainc's 1e4, and there "
        "SciPy (Boost) needs up to 9.4e-13 (binom_sf at n = 1e8, p = 0.5, 3 standard deviations "
        "above the mean; 3 points of binom_cdf and binom_sf lie between 5e-13 and 1e-12) and "
        "the patched puruspe in fixes/puruspe 9.2e-12 (binom_sf at n = 1e8, p = 0.999). n, p "
        "and k are exact; a careful method takes the "
        "complement from p directly (as Boost's ibetac does) rather than evaluating at a "
        "rounded 1 - p, so no input rounding is involved. 1 at k = n. Results below 2.2e-308 "
        "are judged relative to that number (conventions)"
    ),
    grid_description=_BINOM_K_DESCRIPTION,
    grid=_binom_k_grid,
    mpmath_fn=_mp_binom_cdf,
    scipy_name="scipy.stats.binom.cdf",
    scipy_fn=lambda n, p, k: st.binom.cdf(k, n, p),
)

BINOM_SF = Spec(
    name="binom_sf",
    description="Binomial distribution survival function S(k) = P(X > k) = I_p(k + 1, n - k)",
    inputs=("n", "p", "k"),
    tolerance=1e-12,
    tolerance_reason=(
        "S(k) = I_p(k + 1, n - k), the regularized incomplete beta function, with binom_cdf's "
        "tolerance for the same reasons (the betainc and beta_cdf tolerance before betainc was "
        "tightened to 5e-13; kept at 1e-12 because SciPy needs up to 9.4e-13 here). 0 at "
        "k = n. "
        "Results below 2.2e-308 are judged relative to that number (conventions)"
    ),
    grid_description=f"the binom_cdf grid: {_BINOM_K_DESCRIPTION}",
    grid=_binom_k_grid,
    mpmath_fn=_mp_binom_sf,
    scipy_name="scipy.stats.binom.sf",
    scipy_fn=lambda n, p, k: st.binom.sf(k, n, p),
)

BINOM_PPF = Spec(
    name="binom_ppf",
    description=("Binomial distribution quantile function: the smallest k in 0..n with F(k) >= q"),
    inputs=("n", "p", "q"),
    tolerance=0.0,
    tolerance_reason=(
        "The quantile is a whole number, so the answer is exact or wrong by at least 1. As for "
        "poisson_ppf, every grid q with 0 < q < 1 and 0 < p < 1 is at least 1e-9 (relative to "
        "t = q for q <= 1/2, t = 1 - q above, exact for a double q) away from the tail "
        "probabilities on either side of its quantile, so a method that compares tail "
        "probabilities within the cdf/sf tolerance (1e-12) of the truth with t, using the sf in "
        "the upper half, finds exactly this k. At q = 5e-324, below the smallest normal double, "
        "the tail probabilities next to the quantile are subnormal or smaller, so even a "
        "correctly rounded double cdf cannot always separate them from q: a method has to "
        "compare them in a wider range (for example as logarithms). q = 0 gives 0, q = 1 gives "
        "n (0 when p = 0); when p = 0 or 1 every q in (0, 1) gives 0 or n"
    ),
    grid_description=(
        "n in {1, 5, 20, 171, 1e3, 1e4, 1e6, 1e8} x p in {0, 1e-10, 1e-3, 0.1, 0.5, 0.9, the "
        "double nearest 1 - 1e-10, 1} x the gamma_ppf probabilities q (0, 5e-324, 1e-300, "
        "1e-100, 1e-50, 1e-20, 1e-10, 1e-5, 1e-3, 0.01, 0.05, 0.1, 0.25, 0.4, 1/2 - 1e-10, "
        "1/2, 1/2 + 1e-10, 0.6, 0.75, 0.9, 0.95, 0.99, 0.999, 1 - 1e-5, 1 - 1e-10, 1 - 1e-15, "
        "1), leaving out the points where q is within 1e-9 of a step of the cdf next to its "
        "quantile (where the answer depends on the last bit of q)"
    ),
    grid=_binom_ppf_grid,
    mpmath_fn=_mp_binom_ppf,
    scipy_name="scipy.stats.binom.ppf",
    scipy_fn=lambda n, p, q: st.binom.ppf(q, n, p),
)

BINOM_ISF = Spec(
    name="binom_isf",
    description=(
        "Binomial distribution inverse survival function: the smallest k in 0..n with "
        "S(k) = P(X > k) <= q"
    ),
    inputs=("n", "p", "q"),
    tolerance=0.0,
    tolerance_reason=(
        "A whole number, exact or wrong by at least 1, as for binom_ppf: every grid q with "
        "0 < q < 1 and 0 < p < 1 is at least 1e-9 (relative to t = q for q <= 1/2, t = 1 - q above, "
        "exact for a double q) away from the tail probabilities on either side of its answer, so "
        "a method that compares tail probabilities within the cdf/sf tolerance (1e-12) of the "
        "truth with t finds exactly this k. For subnormal q the sf values next to the answer are "
        "subnormal too, so doubles alone cannot always separate them from q: a method has to "
        "compare them in a wider range (for example as logarithms). q = 0 gives n (0 when p = 0) "
        "and q = 1 gives 0; when p = 0 or 1 every q in (0, 1) gives 0 or n. SciPy fails 243 points: "
        "it inverts the cdf at the rounded 1 - q, so every q <= 1e-20 gives n, and it returns -1 at "
        "q = 1, its convention for the point below the support"
    ),
    grid_description=(
        "n in {1, 4, 5, 20, 1e3, 1e6, 1e8} x p in {0, 1e-10, 1e-3, 0.1, 0.5, 0.9, the "
        f"double nearest 1 - 1e-10, 1}} x {_ISF_Q_DESCRIPTION}, leaving out the points where q is "
        "within 1e-9 of a step of the sf next to its answer (where it depends on the last bit of q)"
    ),
    grid=_binom_isf_grid,
    mpmath_fn=_mp_binom_isf,
    scipy_name="scipy.stats.binom.isf",
    scipy_fn=lambda n, p, q: st.binom.isf(q, n, p),
)

# --- Geometric distribution (success probability p, support k = 1, 2, ...) ------

# The number of trials up to and including the first success (statrs's and
# SciPy's convention): pmf(k) = p (1 - p)^(k - 1) for k >= 1, S(k) = P(X > k) =
# (1 - p)^k and F(k) = 1 - (1 - p)^k. Every power is formed as
# exp(k log1p(-p)) from the exact double p, so 1 - p is never rounded and
# nothing cancels (F uses -expm1). Success probabilities from 1e-300 to 1
# (the degenerate distribution at k = 1), including the doubles 1e-17 and
# 1 - 1e-10, where rounding 1 - p to a double matters.
_GEOM_P = (1e-300, 1e-100, 1e-20, 1e-17, 1e-10, 1e-5, 1e-3, 0.01, 0.1, 0.25, 0.5, 0.75,
           0.9, 0.99, 1 - 1e-10, 1.0)  # fmt: skip
# Counts: 0 (below the support), small ones, decades to 1e18 (beyond 2^53), and
# the whole numbers next to 2^31 and 2^32 (the ends of a 32-bit integer), plus
# the bulk k = ceil(c / p) below, where the tail (1 - p)^k is about e^-c.
_GEOM_K = (0.0, 1.0, 2.0, 3.0, 5.0, 10.0, 20.0, 50.0, 100.0, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8,
           1e10, 1e15, 1e18, 2.0**31 - 1, 2.0**31, 2.0**31 + 1, 2.0**32, 2.0**32 + 1)  # fmt: skip
_GEOM_C = (1e-3, 0.1, 1.0, 3.0, 10.0, 30.0, 100.0, 300.0, 700.0)


def _geom_k_grid() -> list[tuple[float, float]]:
    points = set()
    for p in _GEOM_P:
        points.update((p, k) for k in _GEOM_K)
        for c in _GEOM_C:
            k = float(math.ceil(c / p))
            if 1 <= k <= 1e18:
                points.add((p, k))
    return sorted(points)


def _geom_logpmf_tags(p: float, k: float) -> list[str]:
    # log pmf = log 0 = -inf below the support (k = 0) and, for p = 1 (all the
    # mass at k = 1), at every k > 1: a pole of the logarithm, as for binom_logpmf.
    return [POLE] if k == 0 or (p == 1 and k != 1) else []


def _geom_extra_bits(p: mpmath.mpf) -> int:
    """Extra working bits: 100, plus log2(1 / p) for small p. Counts reach 1e18,
    and for small p the results are k p times 1 + O(k p), so a result can lie
    within p of a rounding tie (cdf(1e-100, 50) = 50 p (1 - 24.5 p + ...),
    where 50 p is a tie); the extra bits resolve that at both precisions."""
    return 100 + max(0, -int(mpmath.mag(p)))


def _mp_geom_log_tail(p: mpmath.mpf, k: mpmath.mpf) -> mpmath.mpf:
    """log S(k) = k log(1 - p) = k log1p(-p), -inf at p = 1 (k >= 1), 0 at k = 0."""
    if k == 0:
        return mpmath.mpf(0)
    if p == 1:
        return mpmath.mpf("-inf")
    with mpmath.extraprec(_geom_extra_bits(p)):
        return k * mpmath.log1p(-p)


def _mp_geom_logpmf(p: mpmath.mpf, k: mpmath.mpf) -> mpmath.mpf:
    """log pmf(k) = (k - 1) log1p(-p) + log(p), k >= 1 (0 at p = 1, k = 1)."""
    if k == 0 or (p == 1 and k != 1):
        raise ValueError(f"geom_logpmf({p}, {k}): log 0, tagged pole")
    if p == 1:
        return mpmath.mpf(0)
    with mpmath.extraprec(_geom_extra_bits(p)):
        return _mp_geom_log_tail(p, k - 1) + mpmath.log(p)


def _mp_geom_pmf(p: mpmath.mpf, k: mpmath.mpf) -> mpmath.mpf:
    if k == 0 or (p == 1 and k != 1):
        return mpmath.mpf(0)
    with mpmath.extraprec(_geom_extra_bits(p)):
        return mpmath.exp(_mp_geom_logpmf(p, k))


def _mp_geom_cdf(p: mpmath.mpf, k: mpmath.mpf) -> mpmath.mpf:
    """F(k) = 1 - (1 - p)^k = -expm1(k log1p(-p)); 0 at k = 0."""
    with mpmath.extraprec(_geom_extra_bits(p)):
        return -mpmath.expm1(_mp_geom_log_tail(p, k))


def _mp_geom_sf(p: mpmath.mpf, k: mpmath.mpf) -> mpmath.mpf:
    """S(k) = P(X > k) = (1 - p)^k = exp(k log1p(-p)); 1 at k = 0."""
    with mpmath.extraprec(_geom_extra_bits(p)):
        return mpmath.exp(_mp_geom_log_tail(p, k))


# As for poisson_ppf: every grid q must lie at least this far (relative to the
# tail probability used) from the tail values on either side of its quantile.
GEOM_PPF_MARGIN = POISSON_PPF_MARGIN


def geom_ppf_bracket(
    p: mpmath.mpf, level: mpmath.mpf
) -> tuple[int, mpmath.mpf, mpmath.mpf, mpmath.mpf]:
    """(k, t, tail(k), tail(k - 1)) for the quantile k = min{k >= 1 : F(k) >= level},
    0 < level < 1 and 0 < p < 1.

    As poisson_ppf_bracket: for level <= 1/2 the tail is the cdf F and t = level
    (F(k - 1) < t <= F(k)); above, the sf S and t = 1 - level, exact for a double
    (S(k) <= t < S(k - 1)). Since S(k) = (1 - p)^k, F(k) >= level exactly when
    k >= x = log1p(-level) / log1p(-p), so k = max(1, ceil(x)); both tail values
    come from the routes above (tail(0) is 0 for the cdf and 1 for the sf)."""
    lower = level <= mpmath.mpf(1) / 2
    t = level if lower else 1 - level
    with mpmath.extraprec(100):
        x = mpmath.log1p(-level) / mpmath.log1p(-p)
        k = max(1, int(mpmath.ceil(x)))
        tail = _mp_geom_cdf if lower else _mp_geom_sf
        return k, t, tail(p, mpmath.mpf(k)), tail(p, mpmath.mpf(k - 1))


def _geom_ppf_degenerate(p: mpmath.mpf, level: mpmath.mpf) -> mpmath.mpf | None:
    """The quantile where no search is needed: 1 (the first point of the
    support) at level 0, and for p = 1 (all the mass at 1) at every level."""
    if level == 0 or p == 1:
        return mpmath.mpf(1)
    return None


def geom_ppf_on_step(p: float, level: float) -> bool:
    """True if level lies within GEOM_PPF_MARGIN of a step of the cdf next to its
    quantile (only possible for 0 < level < 1 and p < 1)."""
    p_mp, level_mp = mpmath.mpf(p), mpmath.mpf(level)
    if level == 1 or _geom_ppf_degenerate(p_mp, level_mp) is not None:
        return False
    _, t, here, before = geom_ppf_bracket(p_mp, level_mp)
    return any(abs(tail - t) < GEOM_PPF_MARGIN * t for tail in (here, before))


def _geom_ppf_tags(p: float, q: float) -> list[str]:
    # The quantile is +inf at q = 1 unless p = 1 (all the mass at k = 1, so 1).
    return [POLE] if q == 1.0 and p < 1.0 else []


def _mp_geom_ppf(p: mpmath.mpf, level: mpmath.mpf) -> mpmath.mpf:
    """The smallest k >= 1 with F(k) >= level. Refuses a point closer than
    GEOM_PPF_MARGIN to a step of the cdf."""
    known = _geom_ppf_degenerate(p, level)
    if known is not None:
        return known
    if level == 1:
        raise ValueError(f"geom_ppf({p}, 1): +inf, tagged pole")
    k, t, here, before = geom_ppf_bracket(p, level)
    for tail in (here, before):
        if abs(tail - t) < GEOM_PPF_MARGIN * t:
            raise ArithmeticError(f"geom_ppf({p}, {level}): within the margin of a step")
    return mpmath.mpf(k)


def _geom_ppf_grid() -> list[tuple[float, float]]:
    # The gamma_ppf probabilities, q = 1 included (tagged pole unless p = 1).
    # Points within the margin of a step are left out: for p = 1/2, q = 1/2 is
    # F(1) itself; and for small p each step of the cdf is too small (about p
    # relative to the tail) to place a level near 1/2 or in the upper tail
    # 1e-9 away from it, so those levels are left out there too.
    levels = sorted({level for _, level in _gamma_ppf_grid()})
    points = []
    with mpmath.workdps(30):
        for p, level in itertools.product(_GEOM_P, levels):
            if not geom_ppf_on_step(p, level):
                points.append((p, level))
    return points


_GEOM_P_DESCRIPTION = (
    "p in {1e-300, 1e-100, 1e-20, 1e-17, 1e-10, 1e-5, 1e-3, 0.01, 0.1, 0.25, 0.5, 0.75, 0.9, "
    "0.99, the double nearest 1 - 1e-10, 1}"
)
_GEOM_K_DESCRIPTION = (
    f"{_GEOM_P_DESCRIPTION} x k in {{0, 1, 2, 3, 5, 10, 20, 50, 100, 1e3, 1e4, 1e5, 1e6, 1e7, "
    "1e8, 1e10, 1e15, 1e18, 2^31 - 1, 2^31, 2^31 + 1, 2^32, 2^32 + 1}, plus k = ceil(c / p) "
    "for c in {1e-3, 0.1, 1, 3, 10, 30, 100, 300, 700} where at most 1e18"
)

GEOM_PMF = Spec(
    name="geom_pmf",
    description=(
        "Geometric distribution probability mass function p (1 - p)^(k - 1) (trials up to the "
        "first success, success probability p, k >= 1)"
    ),
    inputs=("p", "k"),
    tolerance=2e-13,
    tolerance_reason=(
        "p and k are exact. A careful method forms log pmf = (k - 1) log1p(-p) + log(p) to "
        "within a few ulps (log1p of the exact -p, so 1 - p is never rounded; both terms have "
        "the same sign, so nothing cancels) and exponentiates it, so the relative error is "
        "about |log pmf| 2^-53: at most 7.9e-14 at a normal result (|log pmf| <= 708.4; "
        "tested). 2e-13 as for poisson_pmf and binom_pmf. Rounding 1 - p to a double moves "
        "(1 - p)^(k - 1) by up to (k - 1) 1.1e-16 relative. 0 at k = 0 (below the support). "
        "Results below 2.2e-308 are judged relative to that number (conventions)"
    ),
    grid_description=_GEOM_K_DESCRIPTION,
    grid=_geom_k_grid,
    mpmath_fn=_mp_geom_pmf,
    scipy_name="scipy.stats.geom.pmf",
    scipy_fn=lambda p, k: st.geom.pmf(k, p),
)

GEOM_LOGPMF = Spec(
    name="geom_logpmf",
    description="Geometric distribution log probability mass function (k - 1) log(1 - p) + log(p)",
    inputs=("p", "k"),
    tolerance=1e-13,
    tolerance_reason=(
        "p and k are exact. (k - 1) log1p(-p) + log(p) is formed to within a few ulps: both "
        "terms are at most 0, so the sum cannot cancel, and log(p) near p = 1 is log1p(p - 1) "
        "with p - 1 exact. 1e-13 as for the other functions. k = 0 (below the support) and, "
        "for p = 1, every k > 1 are tagged pole (log pmf = log 0)"
    ),
    grid_description=(
        f"{_GEOM_K_DESCRIPTION}; k = 0, and every k > 1 where p = 1, are tagged pole "
        "(log pmf = log 0)"
    ),
    grid=_geom_k_grid,
    mpmath_fn=_mp_geom_logpmf,
    scipy_name="scipy.stats.geom.logpmf",
    scipy_fn=lambda p, k: st.geom.logpmf(k, p),
    input_tags=_geom_logpmf_tags,
)

GEOM_CDF = Spec(
    name="geom_cdf",
    description="Geometric distribution cumulative distribution function F(k) = 1 - (1 - p)^k",
    inputs=("p", "k"),
    tolerance=1e-13,
    tolerance_reason=(
        "p and k are exact. A careful method forms t = k log1p(-p) to within about an ulp and "
        "returns -expm1(t); the condition number of -expm1 is |t e^t / (1 - e^t)| <= 1, so "
        "the result is within a few ulps. 1e-13 as for expon_cdf. 0 at k = 0"
    ),
    grid_description=_GEOM_K_DESCRIPTION,
    grid=_geom_k_grid,
    mpmath_fn=_mp_geom_cdf,
    scipy_name="scipy.stats.geom.cdf",
    scipy_fn=lambda p, k: st.geom.cdf(k, p),
)

GEOM_SF = Spec(
    name="geom_sf",
    description="Geometric distribution survival function S(k) = P(X > k) = (1 - p)^k",
    inputs=("p", "k"),
    tolerance=2e-13,
    tolerance_reason=(
        "p and k are exact. A careful method forms t = k log1p(-p) to within about an ulp and "
        "exponentiates it, so the relative error is about |t| 2^-53: at most 7.9e-14 at a "
        "normal result (|t| <= 708.4; tested). 2e-13 as for geom_pmf. 1 at k = 0. Results "
        "below 2.2e-308 are judged relative to that number (conventions)"
    ),
    grid_description=f"the geom_cdf grid: {_GEOM_K_DESCRIPTION}",
    grid=_geom_k_grid,
    mpmath_fn=_mp_geom_sf,
    scipy_name="scipy.stats.geom.sf",
    scipy_fn=lambda p, k: st.geom.sf(k, p),
)

GEOM_PPF = Spec(
    name="geom_ppf",
    description="Geometric distribution quantile function: the smallest k >= 1 with F(k) >= q",
    inputs=("p", "q"),
    tolerance=0.0,
    tolerance_reason=(
        "The quantile is a whole number, so the answer is exact or wrong by at least 1. As for "
        "poisson_ppf, every grid q with 0 < q < 1 and p < 1 is at least 1e-9 (relative to "
        "t = q for q <= 1/2, t = 1 - q above, exact for a double q) away from the tail "
        "probabilities on either side of its quantile, so a method that compares tail "
        "probabilities within the cdf/sf tolerance (2e-13) of the truth with t, using the sf in "
        "the upper half, finds exactly this k; so does the closed form ceil(log1p(-q) / "
        "log1p(-p)) computed to within a few ulps (on the grid x = log1p(-q) / log1p(-p) is at "
        "least 3.5e-9 x from a whole number; tested). q = 0 gives 1, the first point of the "
        "support (SciPy returns 0 there, one below it); when p = 1 every q gives 1. At q = 1 "
        "the quantile is +inf for p < 1: tagged pole"
    ),
    grid_description=(
        f"{_GEOM_P_DESCRIPTION} x the gamma_ppf probabilities q (0, 5e-324, 1e-300, 1e-100, "
        "1e-50, 1e-20, 1e-10, 1e-5, 1e-3, 0.01, 0.05, 0.1, 0.25, 0.4, 1/2 - 1e-10, 1/2, "
        "1/2 + 1e-10, 0.6, 0.75, 0.9, 0.95, 0.99, 0.999, 1 - 1e-5, 1 - 1e-10, 1 - 1e-15, 1), "
        "leaving out the points where q is within 1e-9 of a step of the cdf next to its "
        "quantile (where the answer depends on the last bit of q, or the steps are too small "
        "to place q 1e-9 from them, as for small p near q = 1/2 and in the upper tail); "
        "q = 1 is tagged pole for p < 1"
    ),
    grid=_geom_ppf_grid,
    mpmath_fn=_mp_geom_ppf,
    scipy_name="scipy.stats.geom.ppf",
    scipy_fn=lambda p, q: st.geom.ppf(q, p),
    input_tags=_geom_ppf_tags,
)

# --- Negative binomial distribution (r successes, success probability p) -------

# The number of failures before the r-th success (statrs's and SciPy's
# convention; r > 0 need not be whole): pmf(k) = Gamma(r + k) / (Gamma(r) k!)
# p^r (1 - p)^k for k >= 0. The tails are regularized incomplete beta
# functions: F(k) = P(X <= k) = I_p(r, k + 1) and S(k) = P(X > k) =
# 1 - I_p(r, k + 1). For whole r this is the binomial relation (at least r
# successes in r + k trials, A&S 26.5.24 with n = r + k); it holds for every
# real r > 0 (it is how Boost's negative_binomial cdf and SciPy's nbdtr are
# defined), and the tests check it against the finite pmf sum for fractional
# r. Both tails use the beta_cdf and beta_sf routes at x = p with 1 - p exact,
# so neither forms 1 minus a number near 1. p = 1 puts all the mass at k = 0;
# p = 0 (allowed by statrs, not a distribution) is left out.
_NBINOM_R = (0.01, 0.5, 1.0, 2.5, 10.0, 100.0, 1e3, 1e4, 1e6, 1e8)
_NBINOM_P = (1e-300, 1e-17, 1e-10, 1e-3, 0.1, 0.5, 0.9, 0.999, 1 - 1e-10, 1.0)
# Counts: small ones and decades to 1e18 (beyond 2^53), plus the bulk
# k = floor(mean + j sd) below, mean = r (1 - p) / p, sd = sqrt(r (1 - p)) / p.
_NBINOM_K = (0.0, 1.0, 2.0, 3.0, 5.0, 10.0, 50.0, 100.0, 1e3, 1e4, 1e6, 1e8, 1e10, 1e15,
             1e18)  # fmt: skip
_NBINOM_J = (-10, -3, -1, 0, 1, 3, 10)


def _nbinom_k_grid() -> list[tuple[float, float, float]]:
    points = set()
    for r, p in itertools.product(_NBINOM_R, _NBINOM_P):
        ks = set(_NBINOM_K)
        mean, sd = r * (1 - p) / p, math.sqrt(r * (1 - p)) / p
        ks |= {float(math.floor(mean + j * sd)) for j in _NBINOM_J if mean + j * sd <= 1e18}
        points.update((r, p, k) for k in ks if 0 <= k <= 1e18)
    return sorted(points)


def _nbinom_logpmf_tags(r: float, p: float, k: float) -> list[str]:
    # At p = 1 all the mass is at k = 0, so log pmf is log 0 = -inf at every
    # other k: a pole of the logarithm, as for binom_logpmf.
    return [POLE] if p == 1 and k != 0 else []


def _nbinom_extra_bits(p: mpmath.mpf) -> int:
    """Extra working bits: 100, plus log2(1 / p) for small p. The log-gamma
    terms reach 4e19 (k = 1e18) and cancel to the size of the result; and for
    small p a tail value can lie within about p of a rounding tie (for r = 1,
    F(k) = (k + 1) p (1 - k p / 2 + ...)), which the extra bits resolve at both
    precisions, as for the geometric datasets."""
    return 100 + max(0, -int(mpmath.mag(p)))


def _mp_nbinom_logpmf(r: mpmath.mpf, p: mpmath.mpf, k: mpmath.mpf) -> mpmath.mpf:
    """log pmf(k) = log Gamma(r + k) - log Gamma(r) - log k! + r log(p) + k log1p(-p).

    The log-gamma terms reach 4e19 (k = 1e18) and the sum cancels to about
    -20 near the mode; the extra bits keep far more than the working precision.
    At p = 1 all the mass is at k = 0, where log pmf = 0 (the other counts are
    tagged pole)."""
    if p == 1:
        if k != 0:
            raise ValueError(f"nbinom_logpmf({r}, {p}, {k}): log 0, tagged pole")
        return mpmath.mpf(0)
    with mpmath.extraprec(_nbinom_extra_bits(p)):
        log_choose = mpmath.loggamma(r + k) - mpmath.loggamma(r) - mpmath.loggamma(k + 1)
        return log_choose + r * mpmath.log(p) + k * mpmath.log1p(-p)


def _mp_nbinom_pmf(r: mpmath.mpf, p: mpmath.mpf, k: mpmath.mpf) -> mpmath.mpf:
    if p == 1:
        return mpmath.mpf(1) if k == 0 else mpmath.mpf(0)
    with mpmath.extraprec(_nbinom_extra_bits(p)):
        return mpmath.exp(_mp_nbinom_logpmf(r, p, k))


def _mp_nbinom_cdf(r: mpmath.mpf, p: mpmath.mpf, k: mpmath.mpf) -> mpmath.mpf:
    """F(k) = P(X <= k) = I_p(r, k + 1), the beta cdf route (1 at p = 1)."""
    with mpmath.extraprec(_nbinom_extra_bits(p)):
        return _mp_beta_cdf(r, k + 1, p)


def _mp_nbinom_sf(r: mpmath.mpf, p: mpmath.mpf, k: mpmath.mpf) -> mpmath.mpf:
    """S(k) = P(X > k) = 1 - I_p(r, k + 1), the beta sf route (0 at p = 1)."""
    with mpmath.extraprec(_nbinom_extra_bits(p)):
        return _mp_beta_sf(r, k + 1, p)


# As for poisson_ppf: every grid q must lie at least this far (relative to the
# tail probability used) from the tail values on either side of its quantile.
NBINOM_PPF_MARGIN = POISSON_PPF_MARGIN


def _nbinom_ppf_start(r: mpmath.mpf, p: mpmath.mpf, t: mpmath.mpf, lower: bool) -> int:
    """A starting count near the quantile: the normal approximation with the
    Cornish-Fisher skewness term gamma_1 sd (z^2 - 1) / 6, gamma_1 sd =
    (2 - p) / p, z from A&S 26.2.23 at the tail probability t (only a start;
    the search finds the exact k)."""
    with mpmath.workdps(15):
        s = mpmath.sqrt(-2 * mpmath.log(t))
        z = s - (2.515517 + 0.802853 * s + 0.010328 * s**2) / (
            1 + 1.432788 * s + 0.189269 * s**2 + 0.001308 * s**3
        )
        z = -z if lower else z
        q = 1 - p
        guess = r * q / p + z * mpmath.sqrt(r * q) / p + (2 - p) / p * (z * z - 1) / 6
        return int(min(2**62, max(0, mpmath.floor(guess))))


def nbinom_ppf_bracket(
    r: mpmath.mpf, p: mpmath.mpf, level: mpmath.mpf
) -> tuple[int, mpmath.mpf, mpmath.mpf, mpmath.mpf]:
    """(k, t, tail(k), tail(k - 1)) for the quantile k = min{k >= 0 : F(k) >= level},
    0 < level < 1 and 0 < p < 1.

    As poisson_ppf_bracket: for level <= 1/2 the tail is the cdf F and
    t = level (F(k - 1) < t <= F(k)); above, the sf S and t = 1 - level, exact
    for a double (S(k) <= t < S(k - 1)). tail(-1) is 0 (cdf) or 1 (sf). The
    count is found by bisection on whole numbers with the beta routes (each
    tail value from its own route, so nothing accumulates), from a bracket
    grown by doubling steps around a Cornish-Fisher start; the standard
    deviation reaches 3e12 on the grid, too far to walk one count at a time.
    """
    lower = level <= mpmath.mpf(1) / 2
    t = level if lower else 1 - level
    route = _mp_nbinom_cdf if lower else _mp_nbinom_sf
    values: dict[int, mpmath.mpf] = {-1: mpmath.mpf(0) if lower else mpmath.mpf(1)}

    def tail(k: int) -> mpmath.mpf:
        if k not in values:
            values[k] = route(r, p, mpmath.mpf(k))
        return values[k]

    def reached(k: int) -> bool:
        # True when k is at or above the quantile.
        return k >= 0 and (tail(k) >= t if lower else tail(k) <= t)

    with mpmath.extradps(20):
        start = _nbinom_ppf_start(r, p, t, lower)
        step = max(1, int(mpmath.sqrt(r * (1 - p)) / p / 10))
        if reached(start):
            hi, lo = start, start - step
            while reached(lo):
                hi, lo = lo, max(-1, lo - step)
                step *= 2
        else:
            lo, hi = start, start + step
            while not reached(hi):
                lo, hi = hi, hi + step
                step *= 2
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if reached(mid):
                hi = mid
            else:
                lo = mid
        return hi, t, tail(hi), tail(hi - 1)


def _nbinom_ppf_degenerate(p: mpmath.mpf, level: mpmath.mpf) -> mpmath.mpf | None:
    """The quantile where no search is needed: 0 (the first point of the
    support) at level 0, and for p = 1 (all the mass at 0) at every level."""
    if level == 0 or p == 1:
        return mpmath.mpf(0)
    return None


def nbinom_ppf_on_step(r: float, p: float, level: float) -> bool:
    """True if level lies within NBINOM_PPF_MARGIN of a step of the cdf next to
    its quantile (only possible for 0 < level < 1 and p < 1)."""
    r_mp, p_mp, level_mp = mpmath.mpf(r), mpmath.mpf(p), mpmath.mpf(level)
    if level == 1 or _nbinom_ppf_degenerate(p_mp, level_mp) is not None:
        return False
    _, t, here, before = nbinom_ppf_bracket(r_mp, p_mp, level_mp)
    return any(abs(tail - t) < NBINOM_PPF_MARGIN * t for tail in (here, before))


def _nbinom_ppf_tags(r: float, p: float, q: float) -> list[str]:
    # The quantile is +inf at q = 1 unless p = 1 (all the mass at k = 0, so 0).
    return [POLE] if q == 1.0 and p < 1.0 else []


def _mp_nbinom_ppf(r: mpmath.mpf, p: mpmath.mpf, level: mpmath.mpf) -> mpmath.mpf:
    """The smallest k >= 0 with F(k) >= level. Refuses a point closer than
    NBINOM_PPF_MARGIN to a step of the cdf."""
    known = _nbinom_ppf_degenerate(p, level)
    if known is not None:
        return known
    if level == 1:
        raise ValueError(f"nbinom_ppf({r}, {p}, 1): +inf, tagged pole")
    k, t, here, before = nbinom_ppf_bracket(r, p, level)
    for tail in (here, before):
        if abs(tail - t) < NBINOM_PPF_MARGIN * t:
            raise ArithmeticError(f"nbinom_ppf({r}, {p}, {level}): within the margin of a step")
    return mpmath.mpf(k)


# Fewer parameters than the pmf grid, and none whose quantiles pass 2^53, so
# every quantile is an exact double. The largest kept is 454748627 (r = 10,
# p = 1e-10, q = 1e-20): at p = 1e-10 the cdf's steps are so small that most
# levels fall within the margin of a step and are left out, among them every
# level whose quantile would be near 1e15 (r = 1e5).
_NBINOM_PPF_R = (0.01, 0.5, 1.0, 10.0, 1e3, 1e5)
_NBINOM_PPF_P = (1e-10, 1e-3, 0.1, 0.5, 0.9, 0.999, 1 - 1e-10, 1.0)


def _nbinom_ppf_grid() -> list[tuple[float, float, float]]:
    # The gamma_ppf probabilities, q = 1 included (tagged pole unless p = 1).
    # Points within the margin of a step are left out: with round parameters
    # some levels fall on a step (e.g. F(0) = 1/2 for r = 1, p = 1/2), and for
    # large standard deviations each step of the cdf is too small to place a
    # level near the median 1e-9 away from it.
    levels = sorted({level for _, level in _gamma_ppf_grid()})
    points = []
    with mpmath.workdps(30):
        for r, p, level in itertools.product(_NBINOM_PPF_R, _NBINOM_PPF_P, levels):
            if not nbinom_ppf_on_step(r, p, level):
                points.append((r, p, level))
    return points


_NBINOM_RP_DESCRIPTION = (
    "r in {0.01, 0.5, 1, 2.5, 10, 100, 1e3, 1e4, 1e6, 1e8} x p in {1e-300, 1e-17, 1e-10, "
    "1e-3, 0.1, 0.5, 0.9, 0.999, the double nearest 1 - 1e-10, 1}"
)
_NBINOM_K_DESCRIPTION = (
    f"{_NBINOM_RP_DESCRIPTION} x k in {{0, 1, 2, 3, 5, 10, 50, 100, 1e3, 1e4, 1e6, 1e8, 1e10, "
    "1e15, 1e18}, plus k = floor(mean + j sd) for j in {-10, -3, -1, 0, 1, 3, 10}, mean = "
    "r (1 - p) / p, sd = sqrt(r (1 - p)) / p, all where 0 <= k <= 1e18"
)


def _sc_nbinom_pmf(r: float, p: float, k: float) -> float:
    """SciPy's nbinom.pmf, recorded as NaN where it raises OverflowError (Boost's
    ibeta_derivative overflows internally at p = 1e-300 for k >= 1e15)."""
    try:
        return st.nbinom.pmf(k, r, p)
    except OverflowError:
        return math.nan


NBINOM_PMF = Spec(
    name="nbinom_pmf",
    description=(
        "Negative binomial distribution probability mass function Gamma(r + k) / "
        "(Gamma(r) k!) p^r (1 - p)^k (failures before the r-th success, success "
        "probability p)"
    ),
    inputs=("r", "p", "k"),
    tolerance=2e-13,
    tolerance_reason=(
        "r, p and k are exact. A careful method forms the pmf as p / (r + k) times the "
        "binomial-type term x^a y^b / B(a, b) at a = r, b = k + 1, x = p (Boost's "
        "negative_binomial pdf, through ibeta_derivative), whose logarithm it forms to within "
        "a few ulps of itself (Lanczos-based ratios and log1p(-p) for 1 - p, without the "
        "cancelling sum of log-gamma terms), and exponentiates, so the relative error is about "
        "|log pmf| 2^-53: at most 7.9e-14 at a normal result (|log pmf| <= 708.4; tested). "
        "2e-13 as for poisson_pmf and binom_pmf. The naive sum log Gamma(r + k) - log Gamma(r) "
        "- log k! + r log(p) + k log(1 - p) loses about its largest term times 2^-53, and "
        "rounding 1 - p to a double moves the last term by up to k 1.1e-16. At p = 1 the pmf "
        "is 1 at k = 0 and 0 elsewhere. Results below 2.2e-308 are judged relative to that "
        "number (conventions)"
    ),
    grid_description=_NBINOM_K_DESCRIPTION,
    grid=_nbinom_k_grid,
    mpmath_fn=_mp_nbinom_pmf,
    scipy_name="scipy.stats.nbinom.pmf (NaN where it raises OverflowError)",
    scipy_fn=_sc_nbinom_pmf,
)

NBINOM_LOGPMF = Spec(
    name="nbinom_logpmf",
    description=(
        "Negative binomial distribution log probability mass function log Gamma(r + k) - "
        "log Gamma(r) - log k! + r log(p) + k log(1 - p)"
    ),
    inputs=("r", "p", "k"),
    tolerance=1e-13,
    tolerance_reason=(
        "r, p and k are exact. A careful method (Boost's form, as for nbinom_pmf) is within a "
        "few ulps. The value is near 0 only where the pmf is near 1, which on this grid is "
        "k = 0 with r log(p) small (p near 1, or r = 0.01): there it is r log(p), formed to "
        "within an ulp from the exact p (log(p) as log1p(p - 1), p - 1 exact). At p = 1 it is "
        "0 at k = 0 and -inf at every other k (tagged pole). 1e-13 as for the other functions"
    ),
    grid_description=(
        f"{_NBINOM_K_DESCRIPTION}; where p = 1 every k other than 0 is tagged pole "
        "(log pmf = log 0)"
    ),
    grid=_nbinom_k_grid,
    mpmath_fn=_mp_nbinom_logpmf,
    scipy_name="scipy.stats.nbinom.logpmf",
    scipy_fn=lambda r, p, k: st.nbinom.logpmf(k, r, p),
    input_tags=_nbinom_logpmf_tags,
)

NBINOM_CDF = Spec(
    name="nbinom_cdf",
    description=(
        "Negative binomial distribution cumulative distribution function F(k) = I_p(r, k + 1)"
    ),
    inputs=("r", "p", "k"),
    tolerance=1e-12,
    tolerance_reason=(
        "F(k) = I_p(r, k + 1), the regularized incomplete beta function, so it gets the "
        "betainc and beta_cdf tolerance as it stood before 2026-12-11, 1e-12 (accepted by the "
        "owner). It stays at 1e-12 when betainc and beta_cdf go to 5e-13 (docs/tolerance-"
        "proposal.md, part 65), for betainc_large's reason: r reaches 1e8 and k + 1 1e18, far "
        "beyond betainc's 1e4, and there SciPy (Boost) needs up to 9.6e-13 (9 points of "
        "nbinom_cdf and 5 of nbinom_sf lie between 5e-13 and 1e-12, all at r = 1e6 or 1e8) and "
        "the patched puruspe in fixes/puruspe up to 9.7e-13 below 1e-12 (2 points above 5e-13) "
        "and 2.5e-12 beyond it. r, p and k "
        "are exact; k + 1 is exact up to 2^53 and rounds by at most 2^-53 relative above it "
        "(k = 1e15 and 1e18), which moves F by at most about |b dF/db| 2^-53, and a careful "
        "method takes the count as an integer (as Boost does). 1 at p = 1. Results below "
        "2.2e-308 are judged relative to that number (conventions)"
    ),
    grid_description=_NBINOM_K_DESCRIPTION,
    grid=_nbinom_k_grid,
    mpmath_fn=_mp_nbinom_cdf,
    scipy_name="scipy.stats.nbinom.cdf",
    scipy_fn=lambda r, p, k: st.nbinom.cdf(k, r, p),
)

NBINOM_SF = Spec(
    name="nbinom_sf",
    description=(
        "Negative binomial distribution survival function S(k) = P(X > k) = 1 - I_p(r, k + 1)"
    ),
    inputs=("r", "p", "k"),
    tolerance=1e-12,
    tolerance_reason=(
        "S(k) = 1 - I_p(r, k + 1) = I_(1-p)(k + 1, r), with nbinom_cdf's tolerance for the "
        "same reasons (the betainc and beta_sf tolerance before betainc was tightened to "
        "5e-13; kept at 1e-12 because SciPy needs up to 9.4e-13 here). A careful method takes "
        "the "
        "complement from p directly (as Boost's ibetac does) rather than evaluating at a "
        "rounded 1 - p, so no input rounding is involved. 0 at p = 1. Results below 2.2e-308 "
        "are judged relative to that number (conventions)"
    ),
    grid_description=f"the nbinom_cdf grid: {_NBINOM_K_DESCRIPTION}",
    grid=_nbinom_k_grid,
    mpmath_fn=_mp_nbinom_sf,
    scipy_name="scipy.stats.nbinom.sf",
    scipy_fn=lambda r, p, k: st.nbinom.sf(k, r, p),
)

NBINOM_PPF = Spec(
    name="nbinom_ppf",
    description=(
        "Negative binomial distribution quantile function: the smallest k >= 0 with F(k) >= q"
    ),
    inputs=("r", "p", "q"),
    tolerance=0.0,
    tolerance_reason=(
        "The quantile is a whole number (below 2^53 on this grid, so an exact double), so the "
        "answer is exact or wrong by at least 1. As for poisson_ppf, every grid q with "
        "0 < q < 1 and p < 1 is at least 1e-9 (relative to t = q for q <= 1/2, t = 1 - q "
        "above, exact for a double q) away from the tail probabilities on either side of its "
        "quantile, so a method that compares tail probabilities within the cdf/sf tolerance "
        "(1e-12) of the truth with t, using the sf in the upper half, finds exactly this k. At "
        "q = 5e-324, below the smallest normal double, the tail probabilities next to the "
        "quantile can be subnormal, so a method has to compare them in a wider range (for "
        "example as logarithms). q = 0 gives 0, the first point of the support; when p = 1 "
        "every q gives 0. At q = 1 the quantile is +inf for p < 1: tagged pole"
    ),
    grid_description=(
        "r in {0.01, 0.5, 1, 10, 1e3, 1e5} x p in {1e-10, 1e-3, 0.1, 0.5, 0.9, 0.999, the "
        "double nearest 1 - 1e-10, 1} x the gamma_ppf probabilities q (0, 5e-324, 1e-300, "
        "1e-100, 1e-50, 1e-20, 1e-10, 1e-5, 1e-3, 0.01, 0.05, 0.1, 0.25, 0.4, 1/2 - 1e-10, "
        "1/2, 1/2 + 1e-10, 0.6, 0.75, 0.9, 0.95, 0.99, 0.999, 1 - 1e-5, 1 - 1e-10, 1 - 1e-15, "
        "1), leaving out the points where q is within 1e-9 of a step of the cdf next to its "
        "quantile (where the answer depends on the last bit of q, or the steps are too small "
        "to place q 1e-9 from them, as for large standard deviations near the median); q = 1 "
        "is tagged pole for p < 1"
    ),
    grid=_nbinom_ppf_grid,
    mpmath_fn=_mp_nbinom_ppf,
    scipy_name="scipy.stats.nbinom.ppf",
    scipy_fn=lambda r, p, q: st.nbinom.ppf(q, r, p),
    input_tags=_nbinom_ppf_tags,
)


# --- Hypergeometric distribution (population N, successes K, draws n) --------

# The number of successes in n draws without replacement from N items of which
# K are successes (statrs's Hypergeometric::new(N, K, n); SciPy's
# hypergeom(M = N, n = K, N = n)): pmf(k) = C(K, k) C(N - K, n - k) / C(N, n)
# on the support lo <= k <= hi, lo = max(0, n + K - N), hi = min(K, n), and 0
# elsewhere. The cdf and sf are finite sums of pmf terms. All inputs are whole
# numbers (exact as doubles up to 1e18).
_HYPERGEOM_NKN = (
    (2.0, 1.0, 1.0), (10.0, 5.0, 3.0), (20.0, 7.0, 12.0), (50.0, 0.0, 10.0), (50.0, 50.0, 10.0),
    (100.0, 1.0, 10.0), (100.0, 50.0, 50.0), (100.0, 99.0, 60.0), (300.0, 150.0, 150.0),
    (1000.0, 500.0, 500.0), (1000.0, 10.0, 900.0), (1900.0, 1000.0, 700.0),
    (5000.0, 2500.0, 2500.0), (1e4, 5000.0, 5000.0), (1e4, 100.0, 9000.0), (1e4, 9990.0, 20.0),
    (1e5, 3e4, 2e4), (1e6, 100.0, 5e5), (1e6, 5e5, 1000.0), (1e9, 1000.0, 1000.0),
    (1e9, 5e8, 1e4), (1e12, 1e6, 1e6), (1e18, 10.0, 100.0), (1e18, 1000.0, 1000.0),
    (1e18, 5e17, 50.0),
)  # fmt: skip
# Counts: small ones and decades, the ends of the support and the counts just
# outside it, n + 1 (above every draw count), and the bulk k = floor(mean + j sd),
# mean = n K / N, sd^2 = n K (N - K) (N - n) / (N^2 (N - 1)); all 0 <= k <= n + 1.
_HYPERGEOM_K = (0, 1, 2, 3, 5, 10, 50, 100, 1000, 10**4, 10**5, 10**6)
_HYPERGEOM_J = (-10, -5, -3, -2, -1, 0, 1, 2, 3, 5, 10)


def hypergeom_support(population: int, successes: int, draws: int) -> tuple[int, int]:
    """(lo, hi): the smallest and largest count with a nonzero pmf."""
    return max(0, draws + successes - population), min(successes, draws)


def _hypergeom_ints(*values: float | mpmath.mpf) -> tuple[int, ...]:
    ints = tuple(int(v) for v in values)
    assert all(i == v and i >= 0 for i, v in zip(ints, values, strict=True)), values
    return ints


def _hypergeom_k_grid() -> list[tuple[float, float, float, float]]:
    points = set()
    for big_n, big_k, n in _HYPERGEOM_NKN:
        N, K, d = _hypergeom_ints(big_n, big_k, n)
        lo, hi = hypergeom_support(N, K, d)
        ks = set(_HYPERGEOM_K) | {lo - 1, lo, hi, hi + 1, d, d + 1}
        mean = Fraction(d * K, N)
        var = Fraction(d * K * (N - K) * (N - d), N * N * (N - 1))
        sd = math.sqrt(var)
        ks |= {math.floor(mean + j * sd) for j in _HYPERGEOM_J}
        points.update((big_n, big_k, n, float(k)) for k in ks if 0 <= k <= d + 1)
    return sorted(points)


def _hypergeom_logpmf_tags(big_n: float, big_k: float, n: float, k: float) -> list[str]:
    # Outside the support the pmf is 0, so log pmf is log 0 = -inf: a pole of the
    # logarithm, as for binom_logpmf.
    lo, hi = hypergeom_support(*_hypergeom_ints(big_n, big_k, n))
    return [] if lo <= k <= hi else [POLE]


# Working bits beyond the precision: log k! reaches 4.0e19 (k = 1e18), and the
# log pmf, a sum of nine such terms, cancels to the size of the result.
_HYPERGEOM_EXTRA_BITS = 100


def _mp_log_choose(a: int, b: int) -> mpmath.mpf:
    return mpmath.loggamma(a + 1) - mpmath.loggamma(b + 1) - mpmath.loggamma(a - b + 1)


def _mp_hypergeom_logpmf(
    big_n: mpmath.mpf, big_k: mpmath.mpf, n: mpmath.mpf, k: mpmath.mpf
) -> mpmath.mpf:
    """log pmf(k) = log C(K, k) + log C(N - K, n - k) - log C(N, n) from
    log-gamma terms with 100 extra bits (the terms reach 4e19 at N = 1e18).
    Outside the support the pmf is 0 (tagged pole)."""
    N, K, d, x = _hypergeom_ints(big_n, big_k, n, k)
    lo, hi = hypergeom_support(N, K, d)
    if not lo <= x <= hi:
        raise ValueError(f"hypergeom_logpmf({N}, {K}, {d}, {x}): log 0, tagged pole")
    with mpmath.extraprec(_HYPERGEOM_EXTRA_BITS):
        return _mp_log_choose(K, x) + _mp_log_choose(N - K, d - x) - _mp_log_choose(N, d)


def _mp_hypergeom_pmf(
    big_n: mpmath.mpf, big_k: mpmath.mpf, n: mpmath.mpf, k: mpmath.mpf
) -> mpmath.mpf:
    N, K, d, x = _hypergeom_ints(big_n, big_k, n, k)
    lo, hi = hypergeom_support(N, K, d)
    if not lo <= x <= hi:
        return mpmath.mpf(0)
    with mpmath.extraprec(_HYPERGEOM_EXTRA_BITS):
        return mpmath.exp(_mp_hypergeom_logpmf(big_n, big_k, n, k))


def hypergeom_mode(population: int, successes: int, draws: int) -> int:
    """floor((n + 1)(K + 1) / (N + 2)), a most probable count (in the support)."""
    return (draws + 1) * (successes + 1) // (population + 2)


def hypergeom_tail_terms(
    population: int, successes: int, draws: int, start: int, upward: bool, bits: int
) -> list[mpmath.mpf]:
    """pmf(start), pmf(start -+ 1), ... away from the mode, up to the end of the
    support or until the rest is below 2^-bits of the sum so far.

    The first term comes from the log pmf route; each next one from the exact
    ratio pmf(i - 1) / pmf(i) = i (N - K - n + i) / ((K - i + 1)(n - i + 1))
    (downward) or pmf(i + 1) / pmf(i) = (K - i)(n - i) / ((i + 1)(N - K - n + i + 1))
    (upward). The pmf is log-concave (each ratio moves monotonically away from
    the mode), so once the ratio rho is below 1 the rest is at most
    term rho / (1 - rho): the stopping rule is a bound, not an estimate.
    `start` must be in the support, at or below the mode when going down and
    above it when going up."""
    N, K, d = population, successes, draws
    lo, hi = hypergeom_support(N, K, d)
    assert lo <= start <= hi
    i = start
    term = _mp_hypergeom_pmf(*(mpmath.mpf(v) for v in (N, K, d, start)))
    terms = [term]
    total = term
    eps = mpmath.mpf(2) ** -bits
    while (i > lo) if not upward else (i < hi):
        if upward:
            rho = mpmath.mpf((K - i) * (d - i)) / ((i + 1) * (N - K - d + i + 1))
            i += 1
        else:
            rho = mpmath.mpf(i * (N - K - d + i)) / ((K - i + 1) * (d - i + 1))
            i -= 1
        term *= rho
        terms.append(term)
        total += term
        if rho < 1 and term * rho / (1 - rho) < eps * total:
            break
    return terms


def _hypergeom_tails(
    big_n: mpmath.mpf, big_k: mpmath.mpf, n: mpmath.mpf, k: mpmath.mpf
) -> tuple[mpmath.mpf, mpmath.mpf]:
    """(F(k), S(k)) = (P(X <= k), P(X > k)). The tail away from the mode is a
    sum of pmf terms (hypergeom_tail_terms, truncated below 2^-(prec + 20) of
    the sum); the other tail is 1 minus it, formed with the 100 extra bits, so
    neither tail loses relative accuracy."""
    N, K, d = _hypergeom_ints(big_n, big_k, n)
    x = int(k)  # may be lo - 1 = -1 in the quantile search
    assert x == k, k
    lo, hi = hypergeom_support(N, K, d)
    if x < lo:
        return mpmath.mpf(0), mpmath.mpf(1)
    if x >= hi:
        return mpmath.mpf(1), mpmath.mpf(0)
    with mpmath.extraprec(_HYPERGEOM_EXTRA_BITS):
        bits = mpmath.mp.prec + 20
        if x < hypergeom_mode(N, K, d):
            cdf = mpmath.fsum(hypergeom_tail_terms(N, K, d, x, False, bits))
            return cdf, 1 - cdf
        sf = mpmath.fsum(hypergeom_tail_terms(N, K, d, x + 1, True, bits))
        return 1 - sf, sf


def _mp_hypergeom_cdf(
    big_n: mpmath.mpf, big_k: mpmath.mpf, n: mpmath.mpf, k: mpmath.mpf
) -> mpmath.mpf:
    """F(k) = P(X <= k): the sum of pmf(i) for i <= k."""
    return _hypergeom_tails(big_n, big_k, n, k)[0]


def _mp_hypergeom_sf(
    big_n: mpmath.mpf, big_k: mpmath.mpf, n: mpmath.mpf, k: mpmath.mpf
) -> mpmath.mpf:
    """S(k) = P(X > k): the sum of pmf(i) for i > k."""
    return _hypergeom_tails(big_n, big_k, n, k)[1]


# As for poisson_ppf: every grid q must lie at least this far (relative to the
# tail probability used) from the tail values on either side of its quantile.
HYPERGEOM_PPF_MARGIN = POISSON_PPF_MARGIN


def hypergeom_ppf_bracket(
    big_n: mpmath.mpf, big_k: mpmath.mpf, n: mpmath.mpf, level: mpmath.mpf
) -> tuple[int, mpmath.mpf, mpmath.mpf, mpmath.mpf]:
    """(k, t, tail(k), tail(k - 1)) for the quantile k = min{k : F(k) >= level},
    0 < level < 1.

    As poisson_ppf_bracket: for level <= 1/2 the tail is the cdf F and
    t = level (F(k - 1) < t <= F(k)); above, the sf S and t = 1 - level, exact
    for a double (S(k) <= t < S(k - 1)). The count is found by bisection on
    whole numbers over the support (lo - 1 is never reached, hi always is), each
    tail value from its own route."""
    N, K, d = _hypergeom_ints(big_n, big_k, n)
    lo, hi = hypergeom_support(N, K, d)
    lower = level <= mpmath.mpf(1) / 2
    t = level if lower else 1 - level
    values: dict[int, mpmath.mpf] = {}

    def tail(k: int) -> mpmath.mpf:
        if k not in values:
            values[k] = _hypergeom_tails(big_n, big_k, n, mpmath.mpf(k))[0 if lower else 1]
        return values[k]

    def reached(k: int) -> bool:
        return tail(k) >= t if lower else tail(k) <= t

    below, above = lo - 1, hi
    while above - below > 1:
        mid = (below + above) // 2
        if reached(mid):
            above = mid
        else:
            below = mid
    return above, t, tail(above), tail(above - 1)


def _hypergeom_ppf_degenerate(
    big_n: mpmath.mpf, big_k: mpmath.mpf, n: mpmath.mpf, level: mpmath.mpf
) -> mpmath.mpf | None:
    """The quantile where no search is needed: lo (the first point of the
    support) at level 0 and hi (the last) at level 1, and the single point of
    a one-point distribution at every level."""
    lo, hi = hypergeom_support(*_hypergeom_ints(big_n, big_k, n))
    if level == 0 or lo == hi:
        return mpmath.mpf(lo)
    if level == 1:
        return mpmath.mpf(hi)
    return None


def hypergeom_ppf_on_step(big_n: float, big_k: float, n: float, level: float) -> bool:
    """True if level lies within HYPERGEOM_PPF_MARGIN of a step of the cdf next to
    its quantile (only possible for 0 < level < 1 and lo < hi)."""
    args = [mpmath.mpf(v) for v in (big_n, big_k, n, level)]
    if _hypergeom_ppf_degenerate(*args) is not None:
        return False
    _, t, here, before = hypergeom_ppf_bracket(*args)
    return any(abs(tail - t) < HYPERGEOM_PPF_MARGIN * t for tail in (here, before))


def _mp_hypergeom_ppf(
    big_n: mpmath.mpf, big_k: mpmath.mpf, n: mpmath.mpf, level: mpmath.mpf
) -> mpmath.mpf:
    """The smallest k with F(k) >= level. Refuses a point closer than
    HYPERGEOM_PPF_MARGIN to a step of the cdf."""
    known = _hypergeom_ppf_degenerate(big_n, big_k, n, level)
    if known is not None:
        return known
    k, t, here, before = hypergeom_ppf_bracket(big_n, big_k, n, level)
    for tail in (here, before):
        if abs(tail - t) < HYPERGEOM_PPF_MARGIN * t:
            raise ArithmeticError(f"hypergeom_ppf({big_n}, {big_k}, {n}, {level}): on a step")
    return mpmath.mpf(k)


def _hypergeom_ppf_grid() -> list[tuple[float, float, float, float]]:
    # The pmf grid's (N, K, n) x the gamma_ppf probabilities including 0 and 1,
    # leaving out the points within the margin of a step (some levels fall on a
    # step with round parameters, e.g. F(0) = 1/2 at N = 2, K = 1, n = 1).
    levels = sorted({level for _, level in _gamma_ppf_grid()})
    points = []
    with mpmath.workdps(30):
        for (big_n, big_k, n), level in itertools.product(_HYPERGEOM_NKN, levels):
            if not hypergeom_ppf_on_step(big_n, big_k, n, level):
                points.append((big_n, big_k, n, level))
    return points


def _sc_hypergeom(method: str, big_n: float, big_k: float, n: float, x: float) -> float:
    """SciPy's hypergeom.<method>(x, M = N, n = K, N = n), recorded as NaN at
    N = 1e18 without calling it: Boost's hypergeometric functions, which SciPy
    calls, did not return within minutes there (nor at N = 1e14 off the grid;
    N = 1e12 takes milliseconds)."""
    if big_n > 1e12:
        return math.nan
    return float(getattr(st.hypergeom, method)(x, big_n, big_k, n))


_HYPERGEOM_NKN_DESCRIPTION = (
    "(N, K, n) in {(2, 1, 1), (10, 5, 3), (20, 7, 12), (50, 0, 10), (50, 50, 10), (100, 1, 10), "
    "(100, 50, 50), (100, 99, 60), (300, 150, 150), (1000, 500, 500), (1000, 10, 900), "
    "(1900, 1000, 700), (5000, 2500, 2500), (1e4, 5000, 5000), (1e4, 100, 9000), "
    "(1e4, 9990, 20), (1e5, 3e4, 2e4), (1e6, 100, 5e5), (1e6, 5e5, 1000), (1e9, 1000, 1000), "
    "(1e9, 5e8, 1e4), (1e12, 1e6, 1e6), (1e18, 10, 100), (1e18, 1000, 1000), (1e18, 5e17, 50)} "
    "(population N, successes K, draws n)"
)
_HYPERGEOM_K_DESCRIPTION = (
    f"{_HYPERGEOM_NKN_DESCRIPTION} x k in {{0, 1, 2, 3, 5, 10, 50, 100, 1e3, 1e4, 1e5, 1e6, "
    "lo - 1, lo, hi, hi + 1, n, n + 1}, plus k = floor(mean + j sd) for j in {-10, -5, -3, -2, "
    "-1, 0, 1, 2, 3, 5, 10}, mean = n K / N, sd^2 = n K (N - K) (N - n) / (N^2 (N - 1)), all where "
    "0 <= k <= n + 1 (lo = max(0, n + K - N) and hi = min(K, n) are the ends of the support)"
)
_HYPERGEOM_SCIPY = (
    "scipy.stats.hypergeom.{} (x, M = N, n = K, N = n; NaN without a call at N = 1e18)"
)

HYPERGEOM_PMF = Spec(
    name="hypergeom_pmf",
    description=(
        "Hypergeometric distribution probability mass function C(K, k) C(N - K, n - k) / C(N, n) "
        "(successes in n draws without replacement from N items, K of them successes)"
    ),
    inputs=("N", "K", "n", "k"),
    tolerance=2e-13,
    tolerance_reason=(
        "N, K, n and k are whole numbers, exact as doubles. A careful method forms the pmf as "
        "a product of factorial ratios, exactly by prime factorization for small N or through "
        "Lanczos-scaled ratios (Boost's hypergeometric pdf), whose logarithm it has to within a "
        "few ulps of itself without the cancelling sum of log-factorial terms, so the relative "
        "error is about |log pmf| 2^-53: at most 7.9e-14 at a normal result (|log pmf| <= "
        "708.4; tested). 2e-13 as for poisson_pmf, binom_pmf and nbinom_pmf. Outside the "
        "support the pmf is exactly 0. Results below 2.2e-308 are judged relative to that "
        "number (conventions)"
    ),
    grid_description=_HYPERGEOM_K_DESCRIPTION,
    grid=_hypergeom_k_grid,
    mpmath_fn=_mp_hypergeom_pmf,
    scipy_name=_HYPERGEOM_SCIPY.format("pmf"),
    scipy_fn=lambda big_n, big_k, n, k: _sc_hypergeom("pmf", big_n, big_k, n, k),
)

HYPERGEOM_LOGPMF = Spec(
    name="hypergeom_logpmf",
    description=(
        "Hypergeometric distribution log probability mass function log C(K, k) + "
        "log C(N - K, n - k) - log C(N, n)"
    ),
    inputs=("N", "K", "n", "k"),
    tolerance=1e-13,
    tolerance_reason=(
        "The inputs are exact. A careful method (Boost's form, as for hypergeom_pmf) is within "
        "a few ulps. The value is near 0 only where the pmf is near 1, which on this grid is "
        "k = 0 with a small mean n K / N (at N = 1e9 and 1e18) and the one-point distributions "
        "(K = 0 or K = N, where it is exactly 0): at k = 0 it is the sum of log1p(-K / (N - i)) "
        "for i < n, terms of one sign each within a few ulps (tested). Outside the support it "
        "is -inf (tagged pole). 1e-13 as for the other functions"
    ),
    grid_description=(
        f"{_HYPERGEOM_K_DESCRIPTION}; every k outside the support is tagged pole (log pmf = log 0)"
    ),
    grid=_hypergeom_k_grid,
    mpmath_fn=_mp_hypergeom_logpmf,
    scipy_name=_HYPERGEOM_SCIPY.format("logpmf"),
    scipy_fn=lambda big_n, big_k, n, k: _sc_hypergeom("logpmf", big_n, big_k, n, k),
    input_tags=_hypergeom_logpmf_tags,
)

_HYPERGEOM_TAIL_REASON = (
    "The inputs are exact. A careful method (Boost's hypergeometric cdf) forms the tail away "
    "from the mode as its first term (the pmf at k, or at k + 1) times a sum of products of "
    "the exact ratios pmf(i -+ 1) / pmf(i), and the other tail as 1 minus it. The first term "
    "costs about |log pmf| 2^-53 (as hypergeom_pmf) and each ratio step a few ulps (4 2^-53 "
    "per step: two products, a quotient and the sum), so the sum is within "
    "(|log first term| + 4 S) 2^-53 of itself, S the number of steps until the rest is below "
    "2^-53 of it, and 1 minus the sum within that times sum / (1 - sum): at most 2.2e-13 on "
    "this grid at a normal result (tested; S <= 482). 1e-12, the tolerance of the other "
    "discrete cdf and sf datasets. Results below 2.2e-308 are judged relative to that number "
    "(conventions)"
)

HYPERGEOM_CDF = Spec(
    name="hypergeom_cdf",
    description=(
        "Hypergeometric distribution cumulative distribution function F(k) = P(X <= k), the "
        "sum of pmf(i) for i <= k"
    ),
    inputs=("N", "K", "n", "k"),
    tolerance=1e-12,
    tolerance_reason=_HYPERGEOM_TAIL_REASON,
    grid_description=_HYPERGEOM_K_DESCRIPTION,
    grid=_hypergeom_k_grid,
    mpmath_fn=_mp_hypergeom_cdf,
    scipy_name=_HYPERGEOM_SCIPY.format("cdf"),
    scipy_fn=lambda big_n, big_k, n, k: _sc_hypergeom("cdf", big_n, big_k, n, k),
)

HYPERGEOM_SF = Spec(
    name="hypergeom_sf",
    description=(
        "Hypergeometric distribution survival function S(k) = P(X > k), the sum of pmf(i) for i > k"
    ),
    inputs=("N", "K", "n", "k"),
    tolerance=1e-12,
    tolerance_reason=_HYPERGEOM_TAIL_REASON,
    grid_description=f"the hypergeom_cdf grid: {_HYPERGEOM_K_DESCRIPTION}",
    grid=_hypergeom_k_grid,
    mpmath_fn=_mp_hypergeom_sf,
    scipy_name=_HYPERGEOM_SCIPY.format("sf"),
    scipy_fn=lambda big_n, big_k, n, k: _sc_hypergeom("sf", big_n, big_k, n, k),
)

HYPERGEOM_PPF = Spec(
    name="hypergeom_ppf",
    description="Hypergeometric distribution quantile function: the smallest k with F(k) >= q",
    inputs=("N", "K", "n", "q"),
    tolerance=0.0,
    tolerance_reason=(
        "The quantile is a whole number (at most 1e6 here, so an exact double), so the answer "
        "is exact or wrong by at least 1. As for poisson_ppf, every grid q with 0 < q < 1 is "
        "at least 1e-9 (relative to t = q for q <= 1/2, t = 1 - q above, exact for a double q) "
        "away from the tail probabilities on either side of its quantile, so a method that "
        "compares tail probabilities within the cdf/sf tolerance (1e-12) of the truth with t, "
        "using the sf in the upper half, finds exactly this k. At q = 5e-324 the tail "
        "probabilities next to the quantile can be subnormal, so a method has to compare them "
        "in a wider range (for example as logarithms). q = 0 gives lo, the first point of the "
        "support, and q = 1 gives hi, the last (the support is finite: no pole); a one-point "
        "distribution gives its point at every q"
    ),
    grid_description=(
        f"{_HYPERGEOM_NKN_DESCRIPTION} x the gamma_ppf probabilities q (0, 5e-324, 1e-300, "
        "1e-100, 1e-50, 1e-20, 1e-10, 1e-5, 1e-3, 0.01, 0.05, 0.1, 0.25, 0.4, 1/2 - 1e-10, 1/2, "
        "1/2 + 1e-10, 0.6, 0.75, 0.9, 0.95, 0.99, 0.999, 1 - 1e-5, 1 - 1e-10, 1 - 1e-15, 1), "
        "leaving out the points where q is within 1e-9 of a step of the cdf next to its "
        "quantile (where the answer depends on the last bit of q)"
    ),
    grid=_hypergeom_ppf_grid,
    mpmath_fn=_mp_hypergeom_ppf,
    scipy_name=_HYPERGEOM_SCIPY.format("ppf"),
    scipy_fn=lambda big_n, big_k, n, q: _sc_hypergeom("ppf", big_n, big_k, n, q),
)


# --- Discrete uniform distribution (every whole number from a to b) ------------

# statrs's DiscreteUniform(min = a, max = b) on the i64 whole numbers a..=b, both
# ends included; SciPy's randint(low = a, high = b + 1). With n = b - a + 1:
# pmf(k) = 1/n on the support, F(k) = (k - a + 1)/n and S(k) = (b - k)/n there.
# Every value is an exact rational, so mpmath only rounds the final division
# (n is at most 2^64, 20 digits, exact at both precisions). The ends are
# whole-number doubles within i64 (the largest such is 2^63 - 1024): small
# supports, supports far from 0 (from 1e18, where whole numbers are no longer
# all doubles, and beyond +-2^62, where sums of two counts leave i64), and wide
# ones where b - a + 1 is 2^63 or more, beyond i64::MAX = 2^63 - 1.
_RANDINT_AB = (
    (0.0, 0.0), (0.0, 1.0), (1.0, 6.0), (-5.0, 5.0), (-10.0, -3.0), (0.0, 99.0),
    (-1000.0, 1000.0), (1.0, 1e6), (-1e9, 1e9), (0.0, 1e15), (-(2.0**52), 2.0**52),
    (1e18, 1e18 + 1024.0), (2.0**62, 2.0**62 + 4096.0), (-(2.0**62) - 4096.0, -(2.0**62)),
    (0.0, 2.0**63 - 1024.0),
    (-(2.0**62), 0.0), (-(2.0**62), 2.0**62), (-(2.0**63), -1.0), (-(2.0**63), 0.0),
    (-(2.0**63), 2.0**63 - 1024.0),
)  # fmt: skip
# The smallest and largest whole-number doubles that are i64 values.
RANDINT_LOWEST = -(2.0**63)
RANDINT_HIGHEST = 2.0**63 - 1024.0
_RANDINT_FRACTIONS = (0.01, 0.1, 0.25, 0.5, 0.75, 0.9, 0.99)


def _randint_k_candidates(a: float, b: float) -> list[int]:
    """Whole numbers next to and inside the support a..=b: the ends, one either
    side of each end (or the neighbouring double where the whole number next to
    it is not one), 0, and a + floor(f (b - a)) for the fractions above."""
    lo, hi = int(a), int(b)
    out = {0, lo, hi, lo - 1, lo + 1, hi - 1, hi + 1}
    for x in (a, b):
        out.update((int(math.nextafter(x, -math.inf)), int(math.nextafter(x, math.inf))))
    out.update(lo + (hi - lo) * Fraction(f).numerator // Fraction(f).denominator
               for f in _RANDINT_FRACTIONS)  # fmt: skip
    return sorted(out)


def _randint_whole_double(k: int) -> bool:
    """k is exactly a double and an i64 value."""
    return float(k) == k and RANDINT_LOWEST <= k <= RANDINT_HIGHEST


def _randint_k_grid() -> list[tuple[float, float, float]]:
    points = set()
    for a, b in _RANDINT_AB:
        for k in _randint_k_candidates(a, b):
            # Each candidate is rounded to its double and kept if that double
            # is a whole number in i64 range (all are whole numbers).
            k = int(float(k))
            if _randint_whole_double(k):
                points.add((a, b, float(k)))
    return sorted(points)


def _randint_ints(a: mpmath.mpf, b: mpmath.mpf, *rest: mpmath.mpf) -> tuple[int, ...]:
    """The inputs as Python integers (they are whole-number doubles)."""
    values = (a, b, *rest)
    out = tuple(int(v) for v in values)
    if any(mpmath.mpf(i) != v for i, v in zip(out, values, strict=True)):
        raise ValueError(f"randint: inputs {values} are not whole numbers")
    return out


def _randint_logpmf_tags(a: float, b: float, k: float) -> list[str]:
    # log pmf = log 0 = -inf outside the support: a pole of the logarithm, as for
    # hypergeom_logpmf.
    return [POLE] if not a <= k <= b else []


def _mp_randint_pmf(a: mpmath.mpf, b: mpmath.mpf, k: mpmath.mpf) -> mpmath.mpf:
    lo, hi, kk = _randint_ints(a, b, k)
    if not lo <= kk <= hi:
        return mpmath.mpf(0)
    return 1 / mpmath.mpf(hi - lo + 1)


def _mp_randint_logpmf(a: mpmath.mpf, b: mpmath.mpf, k: mpmath.mpf) -> mpmath.mpf:
    lo, hi, kk = _randint_ints(a, b, k)
    if not lo <= kk <= hi:
        raise ValueError(f"randint_logpmf({a}, {b}, {k}): log 0, tagged pole")
    return -mpmath.log(mpmath.mpf(hi - lo + 1))


def _mp_randint_cdf(a: mpmath.mpf, b: mpmath.mpf, k: mpmath.mpf) -> mpmath.mpf:
    """F(k) = (k - a + 1) / n on the support, 0 below it, 1 from b on."""
    lo, hi, kk = _randint_ints(a, b, k)
    m = min(max(kk - lo + 1, 0), hi - lo + 1)
    return mpmath.mpf(m) / mpmath.mpf(hi - lo + 1)


def _mp_randint_sf(a: mpmath.mpf, b: mpmath.mpf, k: mpmath.mpf) -> mpmath.mpf:
    """S(k) = P(X > k) = (b - k) / n on the support, 1 below it, 0 from b on."""
    lo, hi, kk = _randint_ints(a, b, k)
    m = min(max(hi - kk, 0), hi - lo + 1)
    return mpmath.mpf(m) / mpmath.mpf(hi - lo + 1)


# As for poisson_ppf: every grid q must lie at least this far (relative to the
# tail probability used) from the tail values on either side of its quantile.
RANDINT_PPF_MARGIN = POISSON_PPF_MARGIN


def randint_ppf_bracket(
    a: mpmath.mpf, b: mpmath.mpf, level: mpmath.mpf
) -> tuple[int, mpmath.mpf, mpmath.mpf, mpmath.mpf]:
    """(k, t, tail(k), tail(k - 1)) for the quantile k = min{k >= a : F(k) >= level},
    0 < level < 1.

    As poisson_ppf_bracket: for level <= 1/2 the tail is the cdf F and t = level
    (F(k - 1) < t <= F(k)); above, the sf S and t = 1 - level, exact for a double
    (S(k) <= t < S(k - 1)). F(a + m - 1) = m / n, so k = a + m - 1 with
    m = max(1, ceil(level n)), level n being exact in mpmath (a double times an
    integer below 2^64: at most 117 bits, within 50 digits); both tail values
    come from the routes above."""
    lo, hi = _randint_ints(a, b)
    n = hi - lo + 1
    lower = level <= mpmath.mpf(1) / 2
    t = level if lower else 1 - level
    with mpmath.extraprec(130):
        m = max(1, int(mpmath.ceil(level * n)))
    k = lo + m - 1
    tail = _mp_randint_cdf if lower else _mp_randint_sf
    return k, t, tail(a, b, mpmath.mpf(k)), tail(a, b, mpmath.mpf(k - 1))


def randint_ppf_on_step(a: float, b: float, level: float) -> bool:
    """True if level lies within RANDINT_PPF_MARGIN of a step of the cdf next to
    its quantile (only possible for 0 < level < 1 and a < b)."""
    if level in (0.0, 1.0) or a == b:
        return False
    _, t, here, before = randint_ppf_bracket(mpmath.mpf(a), mpmath.mpf(b), mpmath.mpf(level))
    return any(abs(tail - t) < RANDINT_PPF_MARGIN * t for tail in (here, before))


def _mp_randint_ppf(a: mpmath.mpf, b: mpmath.mpf, level: mpmath.mpf) -> mpmath.mpf:
    """The smallest k >= a with F(k) >= level: a at level 0, b at level 1 (the
    support is finite). Refuses a point closer than RANDINT_PPF_MARGIN to a step
    of the cdf."""
    lo, hi = _randint_ints(a, b)
    if level == 0 or lo == hi:
        return mpmath.mpf(lo)
    if level == 1:
        return mpmath.mpf(hi)
    k, t, here, before = randint_ppf_bracket(a, b, level)
    for tail in (here, before):
        if abs(tail - t) < RANDINT_PPF_MARGIN * t:
            raise ArithmeticError(f"randint_ppf({a}, {b}, {level}): within the margin of a step")
    return mpmath.mpf(k)


def _randint_ppf_grid() -> list[tuple[float, float, float]]:
    # The gamma_ppf probabilities, q = 0 and q = 1 included. Points within the
    # margin of a step are left out: for wide supports (n above about 1e9) the
    # steps 1/n are closer than 1e-9 q to most levels, so few levels stay there.
    levels = sorted({level for _, level in _gamma_ppf_grid()})
    points = []
    with mpmath.workdps(50):
        for (a, b), level in itertools.product(_RANDINT_AB, levels):
            if not randint_ppf_on_step(a, b, level):
                points.append((a, b, level))
    return points


def _sc_randint(method: str, a: float, b: float, x: float) -> float:
    """SciPy's randint.<method>(x, low = a, high = b + 1), with the ends passed as
    Python integers (b + 1 is not a double for large b)."""
    return float(getattr(st.randint, method)(x, int(a), int(b) + 1))


_RANDINT_AB_DESCRIPTION = (
    "(a, b) in {(0, 0), (0, 1), (1, 6), (-5, 5), (-10, -3), (0, 99), (-1000, 1000), (1, 1e6), "
    "(-1e9, 1e9), (0, 1e15), (-2^52, 2^52), (1e18, 1e18 + 1024), (2^62, 2^62 + 4096), "
    "(-2^62 - 4096, -2^62), (0, 2^63 - 1024), (-2^62, 0), (-2^62, 2^62), (-2^63, -1), (-2^63, 0), "
    "(-2^63, 2^63 - 1024)} (the support a..=b, both ends included; 2^63 - 1024 is the "
    "largest double below 2^63, so every end is an i64 value)"
)
_RANDINT_K_DESCRIPTION = (
    f"{_RANDINT_AB_DESCRIPTION} x k in {{0, a - 1, a, a + 1, b - 1, b, b + 1, the doubles "
    "next to a and b}, plus k = a + floor(f (b - a)) for f in {0.01, 0.1, 0.25, 0.5, 0.75, "
    "0.9, 0.99}, each rounded to its double and kept where that is an i64 value"
)
_RANDINT_SCIPY = "scipy.stats.randint.{} (x, low = a, high = b + 1)"

RANDINT_PMF = Spec(
    name="randint_pmf",
    description=(
        "Discrete uniform distribution probability mass function 1 / (b - a + 1) on the whole "
        "numbers a..=b"
    ),
    inputs=("a", "b", "k"),
    tolerance=1e-13,
    tolerance_reason=(
        "a, b and k are whole-number doubles. n = b - a + 1 is at most 2^64; a careful method "
        "forms it exactly in a wide integer (or rounded to a double, 1.1e-16 relative) and "
        "divides once, so the result is within two ulps. 1e-13 as for the other functions. "
        "0 outside the support"
    ),
    grid_description=_RANDINT_K_DESCRIPTION,
    grid=_randint_k_grid,
    mpmath_fn=_mp_randint_pmf,
    scipy_name=_RANDINT_SCIPY.format("pmf"),
    scipy_fn=lambda a, b, k: _sc_randint("pmf", a, b, k),
)

RANDINT_LOGPMF = Spec(
    name="randint_logpmf",
    description="Discrete uniform distribution log probability mass function -log(b - a + 1)",
    inputs=("a", "b", "k"),
    tolerance=1e-13,
    tolerance_reason=(
        "a, b and k are whole-number doubles. -log(n) of n = b - a + 1, exact in a wide integer "
        "or rounded to a double (which moves log n by at most 1.1e-16 absolute, at most 1.6e-16 "
        "relative for n >= 2), is within a few ulps; at n = 1 it is exactly 0. 1e-13 as for the "
        "other functions. k outside the support is tagged pole (log pmf = log 0)"
    ),
    grid_description=f"{_RANDINT_K_DESCRIPTION}; k outside a..=b is tagged pole (log 0)",
    grid=_randint_k_grid,
    mpmath_fn=_mp_randint_logpmf,
    scipy_name=_RANDINT_SCIPY.format("logpmf"),
    scipy_fn=lambda a, b, k: _sc_randint("logpmf", a, b, k),
    input_tags=_randint_logpmf_tags,
)

RANDINT_CDF = Spec(
    name="randint_cdf",
    description="Discrete uniform distribution cumulative distribution function (k - a + 1) / n",
    inputs=("a", "b", "k"),
    tolerance=1e-13,
    tolerance_reason=(
        "a, b and k are whole-number doubles. k - a + 1 and n = b - a + 1 are whole numbers up "
        "to 2^64; a careful method forms each exactly (or rounded once, 1.1e-16 relative) and "
        "divides once, so the result is within a few ulps. 1e-13 as for the other functions. "
        "0 below the support, 1 from b on"
    ),
    grid_description=_RANDINT_K_DESCRIPTION,
    grid=_randint_k_grid,
    mpmath_fn=_mp_randint_cdf,
    scipy_name=_RANDINT_SCIPY.format("cdf"),
    scipy_fn=lambda a, b, k: _sc_randint("cdf", a, b, k),
)

RANDINT_SF = Spec(
    name="randint_sf",
    description="Discrete uniform distribution survival function P(X > k) = (b - k) / n",
    inputs=("a", "b", "k"),
    tolerance=1e-13,
    tolerance_reason=(
        "a, b and k are whole-number doubles. b - k and n = b - a + 1 are whole numbers up to "
        "2^64; a careful method forms each exactly (or rounded once, 1.1e-16 relative) and "
        "divides once, so the result is within a few ulps. 1e-13 as for randint_cdf. 1 below "
        "the support, 0 from b on"
    ),
    grid_description=f"the randint_cdf grid: {_RANDINT_K_DESCRIPTION}",
    grid=_randint_k_grid,
    mpmath_fn=_mp_randint_sf,
    scipy_name=_RANDINT_SCIPY.format("sf"),
    scipy_fn=lambda a, b, k: _sc_randint("sf", a, b, k),
)

RANDINT_PPF = Spec(
    name="randint_ppf",
    description=(
        "Discrete uniform distribution quantile function: the smallest k >= a with F(k) >= q"
    ),
    inputs=("a", "b", "q"),
    tolerance=0.0,
    tolerance_reason=(
        "The quantile is a whole number, so the answer is exact or wrong by at least 1. "
        "Quantiles beyond 2^53 are compared as doubles (the output is a double, rounded to "
        "nearest from the exact whole number), so there an error smaller than half the "
        "spacing of doubles is not seen. As for poisson_ppf, every grid q with 0 < q < 1 is at "
        "least 1e-9 (relative to t = q for q <= 1/2, t = 1 - q above, exact for a double q) "
        "away from the tail probabilities on either side of its quantile, so a method that "
        "compares tail probabilities within the cdf/sf tolerance (1e-13) of the truth with t, "
        "using the sf in the upper half, finds exactly this k; so does the closed form "
        "a - 1 + max(1, ceil(q n)) with q n formed exactly. q = 0 gives a and q = 1 gives b "
        "(the support is finite: no pole); a one-point distribution gives its point at every q"
    ),
    grid_description=(
        f"{_RANDINT_AB_DESCRIPTION} x the gamma_ppf probabilities q (0, 5e-324, 1e-300, "
        "1e-100, 1e-50, 1e-20, 1e-10, 1e-5, 1e-3, 0.01, 0.05, 0.1, 0.25, 0.4, 1/2 - 1e-10, 1/2, "
        "1/2 + 1e-10, 0.6, 0.75, 0.9, 0.95, 0.99, 0.999, 1 - 1e-5, 1 - 1e-10, 1 - 1e-15, 1), "
        "leaving out the points where q is within 1e-9 of a step of the cdf next to its "
        "quantile (where the answer depends on the last bit of q, or the steps 1/n are too "
        "close together to place q 1e-9 from them, as for wide supports)"
    ),
    grid=_randint_ppf_grid,
    mpmath_fn=_mp_randint_ppf,
    scipy_name=_RANDINT_SCIPY.format("ppf"),
    scipy_fn=lambda a, b, q: _sc_randint("ppf", a, b, q),
)


# --- Bernoulli distribution (one trial, success probability p) -----------------

# statrs's Bernoulli(p) and SciPy's bernoulli(p) on the counts 0 and 1:
# pmf(0) = 1 - p, pmf(1) = p and pmf(k) = 0 for k >= 2; F(0) = 1 - p and
# F(k) = 1 for k >= 1; S(0) = P(X > 0) = p and S(k) = 0 for k >= 1. Every value
# is p, 1 - p (exact in mpmath: fsub with exact=True), 0 or 1, rounded once;
# the logarithms are log(p) and log(1 - p) of those exact numbers. Success
# probabilities across [0, 1]: the degenerate 0 and 1, the smallest subnormal,
# the doubles next to 2^-54 (below it 1 - p rounds to 1 in double arithmetic),
# 2^-53, and 1 - 2^-53 (the largest double below 1). 5.551115123125784e-17 is
# the double after 2^-54.
_BERNOULLI_P = (
    0.0, 5e-324, 1e-300, 1e-100, 1e-20, 1e-17, 2.0**-54, 5.551115123125784e-17, 1e-16,
    2.0**-53, 1e-15, 1e-10, 1e-5, 1e-3, 0.01, 0.1, 0.25, 1 / 3, 0.5, 0.7, 0.9, 0.999,
    1 - 1e-5, 1 - 1e-10, 1 - 1e-15, 1 - 2.0**-53, 1.0,
)  # fmt: skip
# The support 0 and 1, and counts beyond it up to 1e18 (as for the other
# discrete distributions), where the pmf and the sf are 0 and the cdf is 1.
_BERNOULLI_K = (0.0, 1.0, 2.0, 3.0, 10.0, 1e6, 1e18)


def _bernoulli_k_grid() -> list[tuple[float, float]]:
    return sorted(itertools.product(_BERNOULLI_P, _BERNOULLI_K))


def _bernoulli_logpmf_tags(p: float, k: float) -> list[str]:
    # log pmf = log 0 = -inf where the pmf is 0: every k >= 2, k = 0 at p = 1 and
    # k = 1 at p = 0. A pole of the logarithm, as for binom_logpmf.
    return [POLE] if k >= 2 or (k == 0 and p == 1) or (k == 1 and p == 0) else []


def _bernoulli_count(k: mpmath.mpf) -> int:
    """The count k as a Python integer (it is a whole-number double >= 0)."""
    kk = int(k)
    if mpmath.mpf(kk) != k or kk < 0:
        raise ValueError(f"bernoulli: count {k} is not a whole number >= 0")
    return kk


def _mp_bernoulli_pmf(p: mpmath.mpf, k: mpmath.mpf) -> mpmath.mpf:
    kk = _bernoulli_count(k)
    if kk == 0:
        return mpmath.fsub(1, p, exact=True)
    return p if kk == 1 else mpmath.mpf(0)


def _mp_bernoulli_logpmf(p: mpmath.mpf, k: mpmath.mpf) -> mpmath.mpf:
    """log(1 - p) at k = 0 and log(p) at k = 1, of the exact numbers; -inf
    elsewhere (tagged pole)."""
    value = _mp_bernoulli_pmf(p, k)
    if value == 0:
        raise ValueError(f"bernoulli_logpmf({p}, {k}): log 0, tagged pole")
    return mpmath.log(value)


def _mp_bernoulli_cdf(p: mpmath.mpf, k: mpmath.mpf) -> mpmath.mpf:
    """F(k) = 1 - p at k = 0 (exact), 1 from k = 1 on."""
    return mpmath.fsub(1, p, exact=True) if _bernoulli_count(k) == 0 else mpmath.mpf(1)


def _mp_bernoulli_sf(p: mpmath.mpf, k: mpmath.mpf) -> mpmath.mpf:
    """S(k) = P(X > k) = p at k = 0, 0 from k = 1 on."""
    return p if _bernoulli_count(k) == 0 else mpmath.mpf(0)


# As for poisson_ppf: every grid q must lie at least this far (relative to the
# tail probability used) from the tail values on either side of its quantile.
BERNOULLI_PPF_MARGIN = POISSON_PPF_MARGIN


def bernoulli_ppf_bracket(
    p: mpmath.mpf, level: mpmath.mpf
) -> tuple[int, mpmath.mpf, mpmath.mpf, mpmath.mpf]:
    """(k, t, tail(k), tail(k - 1)) for the quantile k = min{k >= 0 : F(k) >= level},
    0 < level < 1.

    As poisson_ppf_bracket: for level <= 1/2 the tail is the cdf F and t = level
    (F(k - 1) < t <= F(k)); above, the sf S and t = 1 - level, exact for a double
    (S(k) <= t < S(k - 1)). k is 0 where level <= 1 - p (exact) and 1 above;
    F(-1) = 0 and S(-1) = 1."""
    lower = level <= mpmath.mpf(1) / 2
    t = level if lower else 1 - level
    k = 0 if level <= mpmath.fsub(1, p, exact=True) else 1
    if lower:
        tails = [mpmath.mpf(0), mpmath.fsub(1, p, exact=True), mpmath.mpf(1)]  # F(-1), F(0), F(1)
    else:
        tails = [mpmath.mpf(1), p, mpmath.mpf(0)]  # S(-1), S(0), S(1)
    return k, t, tails[k + 1], tails[k]


def bernoulli_ppf_on_step(p: float, level: float) -> bool:
    """True if level lies within BERNOULLI_PPF_MARGIN of a step of the cdf next to
    its quantile (only possible for 0 < level < 1)."""
    if level in (0.0, 1.0):
        return False
    _, t, here, before = bernoulli_ppf_bracket(mpmath.mpf(p), mpmath.mpf(level))
    return any(abs(tail - t) < BERNOULLI_PPF_MARGIN * t for tail in (here, before))


def _mp_bernoulli_ppf(p: mpmath.mpf, level: mpmath.mpf) -> mpmath.mpf:
    """The smallest k >= 0 with F(k) >= level: 0 at level 0; at level 1, 0 when
    p = 0 (F(0) = 1) and 1 otherwise (the support is finite: no pole). Refuses a
    point closer than BERNOULLI_PPF_MARGIN to a step of the cdf."""
    if level == 0:
        return mpmath.mpf(0)
    if level == 1:
        return mpmath.mpf(0 if p == 0 else 1)
    k, t, here, before = bernoulli_ppf_bracket(p, level)
    for tail in (here, before):
        if abs(tail - t) < BERNOULLI_PPF_MARGIN * t:
            raise ArithmeticError(f"bernoulli_ppf({p}, {level}): within the margin of a step")
    return mpmath.mpf(k)


def _bernoulli_ppf_grid() -> list[tuple[float, float]]:
    # The gamma_ppf probabilities, q = 0 and q = 1 included. Points within the
    # margin of a step are left out: where 1 - q is within 1e-9 of p (as for
    # p = 0.5, q = 0.5), the answer depends on the last bit of q.
    levels = sorted({level for _, level in _gamma_ppf_grid()})
    points = []
    with mpmath.workdps(50):
        for p, level in itertools.product(_BERNOULLI_P, levels):
            if not bernoulli_ppf_on_step(p, level):
                points.append((p, level))
    return points


_BERNOULLI_P_DESCRIPTION = (
    "p in {0, 5e-324, 1e-300, 1e-100, 1e-20, 1e-17, 2^-54, the double after 2^-54, 1e-16, "
    "2^-53, 1e-15, 1e-10, 1e-5, 1e-3, 0.01, 0.1, 0.25, the double nearest 1/3, 0.5, 0.7, 0.9, "
    "0.999, the doubles nearest 1 - 1e-5, 1 - 1e-10 and 1 - 1e-15, 1 - 2^-53, 1}"
)
_BERNOULLI_K_DESCRIPTION = f"{_BERNOULLI_P_DESCRIPTION} x k in {{0, 1, 2, 3, 10, 1e6, 1e18}}"

BERNOULLI_PMF = Spec(
    name="bernoulli_pmf",
    description="Bernoulli distribution probability mass function: 1 - p at k = 0, p at k = 1",
    inputs=("p", "k"),
    tolerance=1e-13,
    tolerance_reason=(
        "p and k are exact. The value is p itself, 1 - p (one rounding, 1.1e-16 relative) or "
        "0, so a careful method is within an ulp. 1e-13 as for the other functions. Results "
        "below 2.2e-308 (p = 5e-324) are judged relative to that number (conventions)"
    ),
    grid_description=_BERNOULLI_K_DESCRIPTION,
    grid=_bernoulli_k_grid,
    mpmath_fn=_mp_bernoulli_pmf,
    scipy_name="scipy.stats.bernoulli.pmf",
    scipy_fn=lambda p, k: st.bernoulli.pmf(k, p),
)

BERNOULLI_LOGPMF = Spec(
    name="bernoulli_logpmf",
    description=(
        "Bernoulli distribution log probability mass function: log(1 - p) at k = 0, log(p) at k = 1"
    ),
    inputs=("p", "k"),
    tolerance=1e-13,
    tolerance_reason=(
        "p and k are exact. A careful method forms log1p(-p) from the exact p (no rounded "
        "1 - p) and log(p), each within an ulp of itself, also where the value is near 0 "
        "(p near 0 at k = 0, p near 1 at k = 1). 1e-13 as for the other functions. Where the "
        "pmf is 0 (k >= 2, k = 0 at p = 1, k = 1 at p = 0) the value is -inf and the point is "
        "tagged pole"
    ),
    grid_description=(
        f"{_BERNOULLI_K_DESCRIPTION}; k >= 2, k = 0 at p = 1 and k = 1 at p = 0 are tagged pole "
        "(log pmf = log 0)"
    ),
    grid=_bernoulli_k_grid,
    mpmath_fn=_mp_bernoulli_logpmf,
    scipy_name="scipy.stats.bernoulli.logpmf",
    scipy_fn=lambda p, k: st.bernoulli.logpmf(k, p),
    input_tags=_bernoulli_logpmf_tags,
)

BERNOULLI_CDF = Spec(
    name="bernoulli_cdf",
    description="Bernoulli distribution cumulative distribution function: 1 - p at k = 0, 1 above",
    inputs=("p", "k"),
    tolerance=1e-13,
    tolerance_reason=(
        "p and k are exact. The value is 1 - p (one rounding, 1.1e-16 relative) or 1, so a "
        "careful method is within an ulp. 1e-13 as for the other functions"
    ),
    grid_description=_BERNOULLI_K_DESCRIPTION,
    grid=_bernoulli_k_grid,
    mpmath_fn=_mp_bernoulli_cdf,
    scipy_name="scipy.stats.bernoulli.cdf",
    scipy_fn=lambda p, k: st.bernoulli.cdf(k, p),
)

BERNOULLI_SF = Spec(
    name="bernoulli_sf",
    description="Bernoulli distribution survival function S(k) = P(X > k): p at k = 0, 0 above",
    inputs=("p", "k"),
    tolerance=1e-13,
    tolerance_reason=(
        "p and k are exact. The value is p itself or 0, so a careful method is exact. 1e-13 as "
        "for bernoulli_cdf. Results below 2.2e-308 (p = 5e-324) are judged relative to that "
        "number (conventions)"
    ),
    grid_description=f"the bernoulli_cdf grid: {_BERNOULLI_K_DESCRIPTION}",
    grid=_bernoulli_k_grid,
    mpmath_fn=_mp_bernoulli_sf,
    scipy_name="scipy.stats.bernoulli.sf",
    scipy_fn=lambda p, k: st.bernoulli.sf(k, p),
)

BERNOULLI_PPF = Spec(
    name="bernoulli_ppf",
    description="Bernoulli distribution quantile function: the smallest k >= 0 with F(k) >= q",
    inputs=("p", "q"),
    tolerance=0.0,
    tolerance_reason=(
        "The quantile is 0 or 1, so the answer is exact or wrong by at least 1. As for "
        "poisson_ppf, every grid q with 0 < q < 1 is at least 1e-9 (relative to t = q for "
        "q <= 1/2, t = 1 - q above, exact for a double q) away from the tail probabilities on "
        "either side of its quantile, so a method that compares tail probabilities within the "
        "cdf/sf tolerance (1e-13) of the truth with t, using the sf in the upper half, finds "
        "exactly this k; so does comparing q with 1 - p exactly (q <= 1 - p gives 0). q = 0 "
        "gives 0; q = 1 gives 1, or 0 when p = 0 (the support is finite: no pole)"
    ),
    grid_description=(
        f"{_BERNOULLI_P_DESCRIPTION} x the gamma_ppf probabilities q (0, 5e-324, 1e-300, "
        "1e-100, 1e-50, 1e-20, 1e-10, 1e-5, 1e-3, 0.01, 0.05, 0.1, 0.25, 0.4, 1/2 - 1e-10, 1/2, "
        "1/2 + 1e-10, 0.6, 0.75, 0.9, 0.95, 0.99, 0.999, 1 - 1e-5, 1 - 1e-10, 1 - 1e-15, 1), "
        "leaving out the points where q is within 1e-9 of a step of the cdf next to its "
        "quantile (where the answer depends on the last bit of q)"
    ),
    grid=_bernoulli_ppf_grid,
    mpmath_fn=_mp_bernoulli_ppf,
    scipy_name="scipy.stats.bernoulli.ppf",
    scipy_fn=lambda p, q: st.bernoulli.ppf(q, p),
)


# --- triangular distribution (min a, max b, mode c) ----------------------------

# statrs's Triangular(a, b, c) and SciPy's triang(m, loc=a, scale=w) with
# w = b - a and m = (c - a) / w. For a < x <= c, F(x) = (x - a)^2 / (w (c - a));
# for c < x < b, S(x) = (b - x)^2 / (w (b - c)); F = 1 - S and S = 1 - F on the
# other side. Every value is a rational function of exact doubles. Where the
# smaller tail is the one written as "1 - ..." (F just above the mode when the
# mode is near a, S just below it when the mode is near b), the routes use
# the expansions with positive terms only (no cancellation):
#   w (b - c) F = (c - a)(b - c) + (x - c)((b - c) + (b - x))      (x > c)
#   w (c - a) S = (b - c)(c - a) + (c - x)((x - a) + (c - a))      (x <= c)
# Parameters: the symmetric standard case, the mode at either end and 2^-30
# from either end (where "1 - ..." cancels for small results), a width that
# is not a power of two, shifted supports on both sides of 0, tiny and huge
# widths (2^-500, 2^-1000, 2^500, 2^1000: the squares and products in
# double arithmetic underflow or overflow at the extremes) and a support from
# -2^1023 to 2^1023, whose width exceeds the largest double.
_BIG_TRIANG = 2.0**1023
_TRIANG_PARAMETERS = (
    (0.0, 1.0, 0.5), (0.0, 1.0, 0.0), (0.0, 1.0, 1.0), (0.0, 1.0, 2.0**-30),
    (0.0, 1.0, 1 - 2.0**-30), (0.0, 3.0, 1.0), (100.0, 104.0, 103.0), (-10.0, -6.0, -9.0),
    (0.0, 2.0**-500, 2.0**-502), (0.0, 2.0**-1000, 2.0**-1001), (0.0, 2.0**500, 2.0**499),
    (0.0, 2.0**1000, 2.0**999), (-_BIG_TRIANG, _BIG_TRIANG, _BIG_TRIANG / 2),
)  # fmt: skip
# t = (x - a) / w: the support in steps of 1/64, both ends at 2^-j, points
# 2^-j either side of the mode's position and points outside the support.
_TRIANG_ENDS = (10, 20, 30, 40, 52, 60, 100)
_TRIANG_NEAR_MODE = (10, 20, 40)
_TRIANG_OUTSIDE = (-1.0, -(2.0**-30), 1 + 2.0**-30, 2.0)
# Far outside every support.
_TRIANG_FAR = (-1e308, 1e308)


def _triang_exact_difference(d: mpmath.mpf) -> bool:
    """d is an exact double, or above the largest double with d / 2 an exact
    double (a careful method halves before subtracting)."""
    if abs(d) < mpmath.mpf(2) ** 1024:
        return mpmath.mpf(float(d)) == d
    return mpmath.mpf(float(d / 2)) == d / 2


def _triang_x_grid() -> list[tuple[float, float, float, float]]:
    # x = a + w t, kept where it is an exact, finite double that is 0 or normal
    # and, inside the support, x - a and b - x are exact (halved above the
    # largest double), so every difference a careful method forms is exact.
    points = set()
    for a, b, c in _TRIANG_PARAMETERS:
        # 2400 bits hold every sum and difference on this grid exactly.
        with mpmath.workprec(2400):
            ma, mb, mc = mpmath.mpf(a), mpmath.mpf(b), mpmath.mpf(c)
            w = mb - ma
            m = (mc - ma) / w
            ts = {mpmath.mpf(k) / 64 for k in range(65)}
            ts |= {mpmath.mpf(2) ** -j for j in _TRIANG_ENDS}
            ts |= {1 - mpmath.mpf(2) ** -j for j in _TRIANG_ENDS}
            ts |= {m + s * mpmath.mpf(2) ** -j for j in _TRIANG_NEAR_MODE for s in (-1, 1)}
            ts |= {m} | {mpmath.mpf(t) for t in _TRIANG_OUTSIDE}
            for t in ts:
                exact = ma + w * t
                if abs(exact) >= mpmath.mpf(2) ** 1024:
                    continue
                x = float(exact)
                if mpmath.mpf(x) != exact or not (x == 0 or abs(x) >= 2.0**-1022):
                    continue
                if ma < exact < mb and not (
                    _triang_exact_difference(exact - ma) and _triang_exact_difference(mb - exact)
                ):
                    continue
                points.add((a, b, c, x))
        points |= {(a, b, c, x) for x in _TRIANG_FAR}
    return sorted(points)


def _triang_parts(a: mpmath.mpf, b: mpmath.mpf, c: mpmath.mpf, x: mpmath.mpf):
    """The exact differences w = b - a, c - a, b - c, x - a, b - x, c - x."""
    d = [mpmath.fsub(u, v, exact=True) for u, v in ((b, a), (c, a), (b, c), (x, a), (b, x), (c, x))]
    return tuple(d)


def _mp_triang_cdf(a: mpmath.mpf, b: mpmath.mpf, c: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    """F(x): 0 for x <= a, (x - a)^2 / (w (c - a)) for a < x <= c,
    ((c - a)(b - c) + (x - c)((b - c) + (b - x))) / (w (b - c)) for c < x < b
    (positive terms: equal to 1 - (b - x)^2 / (w (b - c))), 1 for x >= b."""
    if x <= a:
        return mpmath.mpf(0)
    if x >= b:
        return mpmath.mpf(1)
    w, ca, bc, xa, bx, cx = _triang_parts(a, b, c, x)
    with mpmath.extraprec(60):
        if x <= c:
            return xa * xa / (w * ca)
        return (ca * bc + (-cx) * (bc + bx)) / (w * bc)


def _mp_triang_sf(a: mpmath.mpf, b: mpmath.mpf, c: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    """S(x) = 1 - F(x): 1 for x <= a, ((b - c)(c - a) + (c - x)((x - a) + (c - a)))
    / (w (c - a)) for a < x <= c (positive terms: equal to
    1 - (x - a)^2 / (w (c - a))), (b - x)^2 / (w (b - c)) for c < x < b, 0 for
    x >= b."""
    if x <= a:
        return mpmath.mpf(1)
    if x >= b:
        return mpmath.mpf(0)
    w, ca, bc, xa, bx, cx = _triang_parts(a, b, c, x)
    with mpmath.extraprec(60):
        if x <= c:
            return (bc * ca + cx * (xa + ca)) / (w * ca)
        return bx * bx / (w * bc)


def _triang_scipy(a: float, b: float, c: float) -> dict:
    # SciPy's shape is the mode's position m = (c - a) / w in [0, 1]; both are
    # formed in double arithmetic (w is inf for the widest support).
    with np.errstate(all="ignore"):
        w = b - a
        return {"c": (c - a) / w, "loc": a, "scale": w}


def _triang_ppf_grid() -> list[tuple[float, float, float, float]]:
    # The gamma_ppf probabilities (0 and 1 included: the quantile is a and b,
    # finite) and 2^-30, 1 - 2^-30 (the mode's position for two parameter sets).
    ps = sorted({p for _, p in _gamma_ppf_grid()} | {2.0**-30, 1 - 2.0**-30})
    return [(a, b, c, p) for a, b, c in _TRIANG_PARAMETERS for p in ps]


def _triang_ppf_parts(a: mpmath.mpf, b: mpmath.mpf, c: mpmath.mpf, p: mpmath.mpf):
    """(lower, d, e) with d = Q - a and e = b - Q, both formed from positive
    terms only: on the lower branch (p w <= c - a) d = sqrt((c - a) w p) and
    e = w ((b - c) + (c - a)(1 - p)) / (w + d); on the upper branch
    e = sqrt(w (b - c)(1 - p)) and d = w ((c - a) + (b - c) p) / (w + e).
    (The second of each pair is w - d or w - e, rationalised.)"""
    w, ca, bc = (mpmath.fsub(u, v, exact=True) for u, v in ((b, a), (c, a), (b, c)))
    q = mpmath.fsub(1, p, exact=True)
    lower = mpmath.fmul(p, w, exact=True) <= ca
    with mpmath.extraprec(60):
        if lower:
            d = mpmath.sqrt(ca * w * p)
            e = w * (bc + ca * q) / (w + d)
        else:
            e = mpmath.sqrt(w * bc * q)
            d = w * (ca + bc * p) / (w + e)
    return lower, d, e


def _mp_triang_ppf(a: mpmath.mpf, b: mpmath.mpf, c: mpmath.mpf, p: mpmath.mpf) -> mpmath.mpf:
    """Q(p) = a + sqrt((c - a) w p) for p w <= c - a and b - sqrt(w (b - c)(1 - p))
    above: a + d or b - e from _triang_ppf_parts, whichever adds the smaller
    term (they agree; neither cancels by more than a factor of about 20 on this
    grid)."""
    _, d, e = _triang_ppf_parts(a, b, c, p)
    with mpmath.extraprec(60):
        return a + d if d <= e else b - e


def triang_ppf_cancellation(a: float, b: float, c: float, p: float) -> mpmath.mpf:
    """min((|a| + d) / |Q|, (|b| + e) / |Q|): the ulps that adding a to d, or
    subtracting e from b, can cost, for the better of the two."""
    ma, mb = mpmath.mpf(a), mpmath.mpf(b)
    _, d, e = _triang_ppf_parts(ma, mb, mpmath.mpf(c), mpmath.mpf(p))
    x = _mp_triang_ppf(ma, mb, mpmath.mpf(c), mpmath.mpf(p))
    return min(abs(ma) + d, abs(mb) + e) / abs(x)


_TRIANG_PARAMETERS_DESCRIPTION = (
    "(a, b, c) in {(0, 1, 1/2), (0, 1, 0), (0, 1, 1), (0, 1, 2^-30), (0, 1, 1 - 2^-30), "
    "(0, 3, 1), (100, 104, 103), (-10, -6, -9), (0, 2^-500, 2^-502), (0, 2^-1000, 2^-1001), "
    "(0, 2^500, 2^499), (0, 2^1000, 2^999), (-2^1023, 2^1023, 2^1022)}"
)
_TRIANG_X_DESCRIPTION = (
    f"{_TRIANG_PARAMETERS_DESCRIPTION} x x = a + (b - a) t for t = 0..1 step 1/64, t = 2^-j "
    "and 1 - 2^-j (j = 10, 20, 30, 40, 52, 60, 100), t = m and m +- 2^-j (j = 10, 20, 40) "
    "with m = (c - a) / (b - a) the mode's position, and t = -1, -2^-30, 1 + 2^-30, 2, kept "
    "where x is an exact, finite double that is 0 or normal and, inside the support, x - a "
    "and b - x are exact (halved above the largest double); and x = -1e308, 1e308"
)

TRIANG_CDF = Spec(
    name="triang_cdf",
    description=(
        "Triangular distribution cumulative distribution function (x - a)^2 / ((b - a)(c - a)) "
        "(a < x <= c), 1 - (b - x)^2 / ((b - a)(b - c)) (c < x < b) (min a, max b, mode c)"
    ),
    inputs=("a", "b", "c", "x"),
    tolerance=1e-13,
    tolerance_reason=(
        "a, b, c and x are exact doubles and every difference of them on the grid is exact "
        "(halved above the largest double). F is a rational function of those differences, "
        "and a careful method forms it from positive terms only: ((x - a) / w)((x - a) / "
        "(c - a)) below the mode and ((c - a)(b - c) + (x - c)((b - c) + (b - x))) / "
        "(w (b - c)) above it, scaled so that no intermediate overflows or underflows, a few "
        "roundings, each 1.1e-16 relative. 1e-13 as for the other functions; results below "
        "2.2e-308 are judged relative to that number (conventions)"
    ),
    grid_description=f"{_TRIANG_X_DESCRIPTION}; F is 0 for x <= a and 1 for x >= b",
    grid=_triang_x_grid,
    mpmath_fn=_mp_triang_cdf,
    scipy_name="scipy.stats.triang.cdf",
    scipy_fn=lambda a, b, c, x: st.triang.cdf(x, **_triang_scipy(a, b, c)),
)

TRIANG_SF = Spec(
    name="triang_sf",
    description=(
        "Triangular distribution survival function 1 - (x - a)^2 / ((b - a)(c - a)) "
        "(a < x <= c), (b - x)^2 / ((b - a)(b - c)) (c < x < b) (min a, max b, mode c)"
    ),
    inputs=("a", "b", "c", "x"),
    tolerance=1e-13,
    tolerance_reason=(
        "the mirror image of triang_cdf: exact differences, and a careful method forms "
        "((b - c)(c - a) + (c - x)((x - a) + (c - a))) / (w (c - a)) below the mode and "
        "((b - x) / w)((b - x) / (b - c)) above it from positive terms only, a few roundings. "
        "1e-13 as for the other functions; results below 2.2e-308 are judged relative to that "
        "number (conventions)"
    ),
    grid_description=(
        f"the triang_cdf grid: {_TRIANG_X_DESCRIPTION}; S is 1 for x <= a and 0 for x >= b"
    ),
    grid=_triang_x_grid,
    mpmath_fn=_mp_triang_sf,
    scipy_name="scipy.stats.triang.sf",
    scipy_fn=lambda a, b, c, x: st.triang.sf(x, **_triang_scipy(a, b, c)),
)

TRIANG_PPF = Spec(
    name="triang_ppf",
    description=(
        "Triangular distribution quantile function a + sqrt((c - a)(b - a) p) "
        "(p < (c - a) / (b - a)), b - sqrt((b - a)(b - c)(1 - p)) (above)"
    ),
    inputs=("a", "b", "c", "p"),
    tolerance=1e-13,
    tolerance_reason=(
        "a, b, c and p are exact doubles, b - a, c - a, b - c are exact (b - a halved for the "
        "widest support) and 1 - p is exact for p >= 1/2 and within half an ulp below. A "
        "careful method forms d = Q - a and e = b - Q from positive terms only (one of them a "
        "square root, the other its complement rationalised: e = w ((b - c) + (c - a)(1 - p)) "
        "/ (w + d) on the lower branch, d = w ((c - a) + (b - c) p) / (w + e) on the upper), a "
        "few ulps, then the better of a + d and b - e costs min(|a| + d, |b| + e) / |Q| ulps, "
        "at most about 20 on this grid (a = -2^1023, p = 0.4; tested), so the result is within "
        "about 25 ulps, 2.8e-15. 1e-13 as for the other quantiles"
    ),
    grid_description=(
        f"{_TRIANG_PARAMETERS_DESCRIPTION} x the gamma_ppf probabilities (p = 0, 5e-324, "
        "1e-300, 1e-100, 1e-50, 1e-20, 1e-10, 1e-5, 1e-3, 0.01, 0.05, 0.1, 0.25, 0.4, "
        "1/2 - 1e-10, 1/2, 1/2 + 1e-10, 0.6, 0.75, 0.9, 0.95, 0.99, 0.999, 1 - 1e-5, "
        "1 - 1e-10, 1 - 1e-15 and 1) and p = 2^-30, 1 - 2^-30; the quantile is a at p = 0 and "
        "b at p = 1 (finite: no pole)"
    ),
    grid=_triang_ppf_grid,
    mpmath_fn=_mp_triang_ppf,
    scipy_name="scipy.stats.triang.ppf",
    scipy_fn=lambda a, b, c, p: st.triang.ppf(p, **_triang_scipy(a, b, c)),
)


# --- continuous uniform distribution (min a, max b) ----------------------------

# statrs's Uniform(a, b) and SciPy's uniform(loc=a, scale=b - a). Inside the
# support F(x) = (x - a) / (b - a) and S(x) = (b - x) / (b - a); the quantile is
# Q(p) = a + (b - a) p. Every value is a rational function of exact doubles; the
# routes form the differences and the product exactly (mpmath.fsub and fmul
# with exact=True) and round once, so they have no cancellation of their own.
# Parameters: the standard case; supports across 0 where the quantile passes
# through 0 at a probability that is not a power of two ((-1, 2) at p = 1/3,
# (-1, 9) at p = 0.1, (-1e10, 1) near p = 1 - 1e-10: a + (b - a) p cancels
# there); shifted supports on both sides of 0; a width of 2^-40 next to 1;
# tiny and huge widths (2^-1000, 2^1000); (1e308, the largest double), whose
# width is finite; and (-1e308, 1e308) and (-2^1023, 2^1023), whose width
# b - a is above the largest double.
_UNIFORM_PARAMETERS = (
    (0.0, 1.0), (-1.0, 1.0), (0.0, 3.0), (-1.0, 2.0), (-1.0, 9.0), (100.0, 104.0),
    (-10.0, -6.0), (-1e10, 1.0), (1.0, 1 + 2.0**-40), (0.0, 2.0**-1000), (0.0, 2.0**1000),
    (1e308, _MAX_DOUBLE), (-1e308, 1e308), (-(2.0**1023), 2.0**1023),
)  # fmt: skip
# t = (x - a) / (b - a): the support in steps of 1/64, both ends at 2^-j and
# points outside the support.
_UNIFORM_ENDS = (10, 20, 30, 40, 52, 60, 100)
_UNIFORM_OUTSIDE = (-1.0, -(2.0**-30), 1 + 2.0**-30, 2.0)
# Far outside every support, and 0.
_UNIFORM_FIXED = (-1e308, 0.0, 1e308)


def _uniform_x_grid() -> list[tuple[float, float, float]]:
    # x = a + (b - a) t rounded to the nearest double, kept where it is finite
    # and 0 or normal; and x = -1e308, 0, 1e308.
    points = set()
    for a, b in _UNIFORM_PARAMETERS:
        # 2400 bits hold every a + (b - a) t on this grid exactly.
        with mpmath.workprec(2400):
            ma, mb = mpmath.mpf(a), mpmath.mpf(b)
            w = mb - ma
            ts = {mpmath.mpf(k) / 64 for k in range(65)}
            ts |= {mpmath.mpf(2) ** -j for j in _UNIFORM_ENDS}
            ts |= {1 - mpmath.mpf(2) ** -j for j in _UNIFORM_ENDS}
            ts |= {mpmath.mpf(t) for t in _UNIFORM_OUTSIDE}
            for t in ts:
                exact = ma + w * t
                if abs(exact) >= mpmath.mpf(2) ** 1024:
                    continue
                x = float(exact)
                if math.isfinite(x) and (x == 0 or abs(x) >= 2.0**-1022):
                    points.add((a, b, x))
        points |= {(a, b, x) for x in _UNIFORM_FIXED}
    return sorted(points)


def _mp_uniform_cdf(a: mpmath.mpf, b: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    """F(x): 0 for x <= a, (x - a) / (b - a) for a < x < b, 1 for x >= b."""
    if x <= a:
        return mpmath.mpf(0)
    if x >= b:
        return mpmath.mpf(1)
    return mpmath.fsub(x, a, exact=True) / mpmath.fsub(b, a, exact=True)


def _mp_uniform_sf(a: mpmath.mpf, b: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    """S(x) = 1 - F(x): 1 for x <= a, (b - x) / (b - a) for a < x < b, 0 for
    x >= b."""
    if x <= a:
        return mpmath.mpf(1)
    if x >= b:
        return mpmath.mpf(0)
    return mpmath.fsub(b, x, exact=True) / mpmath.fsub(b, a, exact=True)


def _mp_uniform_ppf(a: mpmath.mpf, b: mpmath.mpf, p: mpmath.mpf) -> mpmath.mpf:
    """Q(p) = a + (b - a) p with b - a and the product exact: one rounding."""
    product = mpmath.fmul(mpmath.fsub(b, a, exact=True), p, exact=True)
    return mpmath.fadd(a, product)


def _uniform_scipy(a: float, b: float) -> dict:
    # SciPy's scale is b - a in double arithmetic (inf for the widest supports).
    with np.errstate(all="ignore"):
        return {"loc": a, "scale": b - a}


def _uniform_ppf_grid() -> list[tuple[float, float, float]]:
    # The gamma_ppf probabilities (0 and 1 included: the quantile is a and b,
    # finite) and 1/3, 2/3 (rounded to doubles; (-1, 2) passes through 0 at 1/3).
    ps = sorted({p for _, p in _gamma_ppf_grid()} | {1 / 3, 2 / 3})
    return [(a, b, p) for a, b in _UNIFORM_PARAMETERS for p in ps]


_UNIFORM_PARAMETERS_DESCRIPTION = (
    "(a, b) in {(0, 1), (-1, 1), (0, 3), (-1, 2), (-1, 9), (100, 104), (-10, -6), (-1e10, 1), "
    "(1, 1 + 2^-40), (0, 2^-1000), (0, 2^1000), (1e308, 1.7976931348623157e308), "
    "(-1e308, 1e308), (-2^1023, 2^1023)}"
)
_UNIFORM_X_DESCRIPTION = (
    f"{_UNIFORM_PARAMETERS_DESCRIPTION} x x = a + (b - a) t rounded to the nearest double, for "
    "t = 0..1 step 1/64, t = 2^-j and 1 - 2^-j (j = 10, 20, 30, 40, 52, 60, 100) and "
    "t = -1, -2^-30, 1 + 2^-30, 2, kept where x is finite and 0 or normal; and x = -1e308, 0, "
    "1e308"
)
_UNIFORM_CDF_REASON = (
    "a, b and x are exact doubles. A careful method forms the two differences with one "
    "rounding each (a difference of doubles is rounded relative to itself, so nothing "
    "cancels; it halves the inputs first when b - a is above the largest double) and divides: "
    "three roundings, at most about 1.5 ulps (3.3e-16). 1e-13 as for the other functions; "
    "results below 2.2e-308 are judged relative to that number (conventions)"
)

UNIFORM_CDF = Spec(
    name="uniform_cdf",
    description=(
        "Continuous uniform distribution cumulative distribution function (x - a) / (b - a) "
        "(min a, max b)"
    ),
    inputs=("a", "b", "x"),
    tolerance=1e-13,
    tolerance_reason=f"F = (x - a) / (b - a). {_UNIFORM_CDF_REASON}",
    grid_description=f"{_UNIFORM_X_DESCRIPTION}; F is 0 for x <= a and 1 for x >= b",
    grid=_uniform_x_grid,
    mpmath_fn=_mp_uniform_cdf,
    scipy_name="scipy.stats.uniform.cdf",
    scipy_fn=lambda a, b, x: st.uniform.cdf(x, **_uniform_scipy(a, b)),
)

UNIFORM_SF = Spec(
    name="uniform_sf",
    description=(
        "Continuous uniform distribution survival function (b - x) / (b - a) (min a, max b)"
    ),
    inputs=("a", "b", "x"),
    tolerance=1e-13,
    tolerance_reason=f"S = (b - x) / (b - a). {_UNIFORM_CDF_REASON}",
    grid_description=(
        f"the uniform_cdf grid: {_UNIFORM_X_DESCRIPTION}; S is 1 for x <= a and 0 for x >= b"
    ),
    grid=_uniform_x_grid,
    mpmath_fn=_mp_uniform_sf,
    scipy_name="scipy.stats.uniform.sf",
    scipy_fn=lambda a, b, x: st.uniform.sf(x, **_uniform_scipy(a, b)),
)

UNIFORM_PPF = Spec(
    name="uniform_ppf",
    description="Continuous uniform distribution quantile function a + (b - a) p",
    inputs=("a", "b", "p"),
    tolerance=1e-13,
    tolerance_reason=(
        "a, b and p are exact doubles. A careful method forms b - a exactly as the sum of two "
        "doubles (two-sum; it halves a and b first when b - a is above the largest double) and "
        "then a + (b - a) p with a fused multiply-add plus the low part times p, so it does not "
        "cancel where Q is much smaller than |a| (as the plain a + (b - a) p does): within 1 ulp "
        "at every point of this grid (tested). 1e-13 as for the other quantiles; results below "
        "2.2e-308 are judged relative to that number (conventions)"
    ),
    grid_description=(
        f"{_UNIFORM_PARAMETERS_DESCRIPTION} x the gamma_ppf probabilities (p = 0, 5e-324, "
        "1e-300, 1e-100, 1e-50, 1e-20, 1e-10, 1e-5, 1e-3, 0.01, 0.05, 0.1, 0.25, 0.4, "
        "1/2 - 1e-10, 1/2, 1/2 + 1e-10, 0.6, 0.75, 0.9, 0.95, 0.99, 0.999, 1 - 1e-5, "
        "1 - 1e-10, 1 - 1e-15 and 1) and p = 1/3, 2/3 (rounded); the quantile is a at p = 0 "
        "and b at p = 1 (finite: no pole)"
    ),
    grid=_uniform_ppf_grid,
    mpmath_fn=_mp_uniform_ppf,
    scipy_name="scipy.stats.uniform.ppf",
    scipy_fn=lambda a, b, p: st.uniform.ppf(p, **_uniform_scipy(a, b)),
)


# --- Categorical distribution (finite weights on 0, 1, ..., n - 1) --------------

# statrs's Categorical(w) and SciPy's rv_discrete on the categories 0..n-1 with
# probabilities w_i / S, S = sum of the weights (statrs takes unnormalised
# weights, any finite w_i >= 0 with S > 0). pmf(k) = w_k / S (0 for k >= n),
# F(k) = (w_0 + ... + w_k) / S (1 for k >= n - 1) and S(k) = P(X > k) =
# (w_{k+1} + ... + w_{n-1}) / S: ratios of sums of exact doubles, computed here
# as exact fractions and rounded once. The weight vectors: small exact ones,
# decimals and thirds, zero weights before, between and after the others, the
# smallest subnormal, weights 1e600 apart (a probability that underflows),
# small tails next to 1 (where 1 - F cancels; for (1, 1.000000085e-10), S(0)
# is 2.2e-9 above 1 - q at q = 1 - 1e-10 (beyond the 1e-9 margin), while F(0)
# and q are less than an ulp of 1 apart),
# weights absorbed into a large one in double arithmetic (1e16 + 1 rounds to
# 1e16, 1 + 2^-53 to 1), and large weights whose sum S is just below and above
# the largest double (1.7976931348623157e308).
_CATEGORICAL_W: tuple[tuple[float, ...], ...] = (
    (1.0,),
    (1.0, 1.0),
    (1.0, 2.0, 3.0, 4.0),
    (0.1, 0.2, 0.7),
    (3.0, 3.0, 3.0),
    (0.5, 0.25, 0.125, 0.0625, 0.03125),
    tuple(float(i) for i in range(1, 11)),
    (0.0, 0.0, 1.0),
    (1.0, 0.0, 0.0, 1.0),
    (1.0, 1.0, 0.0, 0.0),
    (5e-324, 5e-324),
    (5e-324, 1.0),
    (1.0, 5e-324),
    (1e-300, 1e300),
    (1e-20, 1.0),
    (1.0, 1e-20),
    (1.0, 1e-10, 1e-10),
    (1.0, 1.000000085e-10),
    (1.0, 2.0**-53, 2.0**-53),
    (1e16, 1.0, 1.0, 1.0),
    (1e300, 1e300, 1e300),
    (1e308, 5e307),
    (1e308, 1e308),
    (1.7976931348623157e308, 1.0, 1.7976931348623157e308),
)
# Counts: every category, the first one past the last, and counts far beyond
# (10, 1e6, 1e18, as for the other discrete distributions).
_CATEGORICAL_K_FAR = (10.0, 1e6, 1e18)

_CATEGORICAL_W_DESCRIPTION = (
    "24 weight vectors w: (1), (1, 1), (1, 2, 3, 4), (0.1, 0.2, 0.7), (3, 3, 3), "
    "(1/2, 1/4, 1/8, 1/16, 1/32), (1, 2, ..., 10), (0, 0, 1), (1, 0, 0, 1), (1, 1, 0, 0), "
    "(5e-324, 5e-324), (5e-324, 1), (1, 5e-324), (1e-300, 1e300), (1e-20, 1), (1, 1e-20), "
    "(1, 1e-10, 1e-10), (1, 1.000000085e-10), (1, 2^-53, 2^-53), (1e16, 1, 1, 1), (1e300, 1e300, 1e300), "
    "(1e308, 5e307), (1e308, 1e308) and (M, 1, M) with M the largest double (the sum of the "
    "last two is above the largest double)"
)
_CATEGORICAL_K_DESCRIPTION = (
    f"{_CATEGORICAL_W_DESCRIPTION} x k in {{0, 1, ..., n}} (n = the number of weights) and "
    "k in {10, 1e6, 1e18}"
)


def _categorical_k_grid() -> list[tuple[tuple[float, ...], float]]:
    points = []
    for w in _CATEGORICAL_W:
        ks = sorted({float(k) for k in range(len(w) + 1)} | set(_CATEGORICAL_K_FAR))
        points.extend((w, k) for k in ks)
    return points


def _categorical_count(k: float | mpmath.mpf) -> int:
    """The count k as a Python integer (it is a whole-number double >= 0)."""
    kk = int(k)
    if kk != k or kk < 0:
        raise ValueError(f"categorical: count {k} is not a whole number >= 0")
    return kk


def _categorical_weights(w) -> list[Fraction]:
    """The weights as exact fractions (each is a finite double >= 0, sum > 0)."""
    weights = [Fraction(float(v)) for v in w]
    if not weights or any(v < 0 for v in weights) or sum(weights) == 0:
        raise ValueError(f"categorical: invalid weights {w}")
    return weights


def categorical_exact(w, k) -> tuple[Fraction, Fraction, Fraction]:
    """pmf(k), F(k) and S(k) = P(X > k) as exact fractions: w_k / S, the sum of
    the weights up to k over S, and the sum of the weights after k over S (each
    a sum of positive terms; no 1 - F)."""
    weights = _categorical_weights(w)
    kk = _categorical_count(k)
    total = sum(weights)
    pmf = weights[kk] / total if kk < len(weights) else Fraction(0)
    below = sum(weights[: kk + 1])
    return pmf, below / total, (total - below) / total


def _categorical_logpmf_tags(w: tuple[float, ...], k: float) -> list[str]:
    # log pmf = log 0 = -inf where the pmf is 0: k >= n, or a zero weight. A pole
    # of the logarithm, as for binom_logpmf.
    kk = _categorical_count(k)
    return [POLE] if kk >= len(w) or w[kk] == 0 else []


def _mp_categorical_pmf(w: list[mpmath.mpf], k: mpmath.mpf) -> mpmath.mpf:
    return _mp_frac(categorical_exact(w, k)[0])


def _mp_categorical_logpmf(w: list[mpmath.mpf], k: mpmath.mpf) -> mpmath.mpf:
    """log(w_k / S): log of the exact ratio where it is at most 1/2, and
    log1p(-(S - w_k) / S) above, with S - w_k the exact sum of the other weights
    (so the value stays accurate where the pmf is near 1). -inf where the pmf is
    0 (tagged pole)."""
    pmf = categorical_exact(w, k)[0]
    if pmf == 0:
        raise ValueError(f"categorical_logpmf({w}, {k}): log 0, tagged pole")
    if pmf <= Fraction(1, 2):
        return mpmath.log(_mp_frac(pmf))
    return mpmath.log1p(-_mp_frac(1 - pmf))


def _mp_categorical_cdf(w: list[mpmath.mpf], k: mpmath.mpf) -> mpmath.mpf:
    return _mp_frac(categorical_exact(w, k)[1])


def _mp_categorical_sf(w: list[mpmath.mpf], k: mpmath.mpf) -> mpmath.mpf:
    return _mp_frac(categorical_exact(w, k)[2])


# As for poisson_ppf: every grid q must lie at least this far (relative to the
# tail probability used) from the tail values on either side of its quantile.
CATEGORICAL_PPF_MARGIN = Fraction(1, 10**9)


def categorical_ppf_bracket(w, level) -> tuple[int, Fraction, Fraction, Fraction]:
    """(k, t, tail(k), tail(k - 1)) for the quantile k = min{k >= 0 : F(k) >= level},
    0 < level < 1, in exact fractions.

    As poisson_ppf_bracket: for level <= 1/2 the tail is the cdf F and t = level
    (F(k - 1) < t <= F(k)); above, the sf S and t = 1 - level, exact for a double
    (S(k) <= t < S(k - 1)). F(-1) = 0 and S(-1) = 1."""
    q = Fraction(float(level))
    lower = q <= Fraction(1, 2)
    t = q if lower else 1 - q
    n = len(_categorical_weights(w))
    k = next(i for i in range(n) if categorical_exact(w, i)[1] >= q)

    def tail(i: int) -> Fraction:
        if i < 0:
            return Fraction(0) if lower else Fraction(1)
        _, cdf, sf = categorical_exact(w, i)
        return cdf if lower else sf

    return k, t, tail(k), tail(k - 1)


def categorical_ppf_on_step(w, level: float) -> bool:
    """True if level lies within CATEGORICAL_PPF_MARGIN of a step of the cdf next
    to its quantile (only possible for 0 < level < 1)."""
    if level in (0.0, 1.0):
        return False
    _, t, here, before = categorical_ppf_bracket(w, level)
    return any(abs(tail - t) < CATEGORICAL_PPF_MARGIN * t for tail in (here, before))


def _mp_categorical_ppf(w: list[mpmath.mpf], level: mpmath.mpf) -> mpmath.mpf:
    """The smallest k >= 0 with F(k) >= level: 0 at level 0; at level 1 the last
    category with a positive weight (the support is finite: no pole). Refuses a
    point closer than CATEGORICAL_PPF_MARGIN to a step of the cdf."""
    weights = _categorical_weights(w)
    if level == 0:
        return mpmath.mpf(0)
    if level == 1:
        return mpmath.mpf(max(i for i, v in enumerate(weights) if v > 0))
    k, t, here, before = categorical_ppf_bracket(w, level)
    for tail in (here, before):
        if abs(tail - t) < CATEGORICAL_PPF_MARGIN * t:
            raise ArithmeticError(f"categorical_ppf({w}, {level}): within the margin of a step")
    return mpmath.mpf(k)


def _categorical_ppf_grid() -> list[tuple[tuple[float, ...], float]]:
    # The gamma_ppf probabilities, q = 0 and q = 1 included. Points within the
    # margin of a step are left out: where q is within 1e-9 of a value of the cdf
    # (as q = 1/2 for w = (1, 1)), the answer depends on the last bit of q.
    levels = sorted({level for _, level in _gamma_ppf_grid()})
    return [
        (w, level)
        for w in _CATEGORICAL_W
        for level in levels
        if not categorical_ppf_on_step(w, level)
    ]


def _categorical_scipy(w: list[float]):
    """SciPy's rv_discrete on 0..n-1 with the weights divided by their (double)
    sum; None where that is refused (the sum overflows, so the probabilities do
    not add up to 1)."""
    weights = np.asarray(w, dtype=float)
    try:
        return st.rv_discrete(values=(np.arange(len(weights)), weights / weights.sum()))
    except ValueError:
        return None


def _sc_categorical(method: str):
    def call(w: list[float], x: float) -> float:
        dist = _categorical_scipy(w)
        return math.nan if dist is None else float(getattr(dist, method)(x))

    return call


_CATEGORICAL_SCIPY_NAME = "scipy.stats.rv_discrete(values=(range(n), w / sum(w)))"

CATEGORICAL_PMF = Spec(
    name="categorical_pmf",
    description="Categorical distribution probability mass function w_k / sum(w)",
    inputs=("w", "k"),
    tolerance=1e-13,
    tolerance_reason=(
        "The weights and k are exact. The value is the ratio of one weight to the sum of all of "
        "them, positive terms only: a careful method sums the weights accurately (compensated "
        "or with fewer than 20 terms, at most 9 roundings of 1.1e-16 each; scaled down first "
        "where the sum overflows) and divides once. 1e-13 as for the other functions. Results "
        "below 2.2e-308 are judged relative to that number (conventions)"
    ),
    grid_description=_CATEGORICAL_K_DESCRIPTION,
    grid=_categorical_k_grid,
    mpmath_fn=_mp_categorical_pmf,
    scipy_name=f"{_CATEGORICAL_SCIPY_NAME}.pmf",
    scipy_fn=_sc_categorical("pmf"),
)

CATEGORICAL_LOGPMF = Spec(
    name="categorical_logpmf",
    description="Categorical distribution log probability mass function log(w_k / sum(w))",
    inputs=("w", "k"),
    tolerance=1e-13,
    tolerance_reason=(
        "The weights and k are exact. A careful method takes the log of the ratio w_k / sum(w) "
        "(as for categorical_pmf) where it is at most 1/2 and a normal double, log(w_k) - "
        "log(sum(w)) where the ratio underflows (the value is then below -708, so the "
        "subtraction loses little), and log1p(-(sum of the other weights) / sum(w)) above 1/2, "
        "where the value is near 0: within a few ulps at every point of this grid (tested). "
        "1e-13 as for the other functions. Where the pmf is 0 (k >= n, or a zero weight) the "
        "value is -inf and the point is tagged pole"
    ),
    grid_description=(
        f"{_CATEGORICAL_K_DESCRIPTION}; k >= n and the categories with weight 0 are tagged pole "
        "(log pmf = log 0)"
    ),
    grid=_categorical_k_grid,
    mpmath_fn=_mp_categorical_logpmf,
    scipy_name=f"{_CATEGORICAL_SCIPY_NAME}.logpmf",
    scipy_fn=_sc_categorical("logpmf"),
    input_tags=_categorical_logpmf_tags,
)

CATEGORICAL_CDF = Spec(
    name="categorical_cdf",
    description="Categorical distribution cumulative distribution function (w_0 + ... + w_k) / sum(w)",
    inputs=("w", "k"),
    tolerance=1e-13,
    tolerance_reason=(
        "The weights and k are exact. The value is a sum of weights over the sum of all of "
        "them, positive terms only, so a careful method (as for categorical_pmf) is within a "
        "few ulps. 1e-13 as for the other functions. Results below 2.2e-308 are judged relative "
        "to that number (conventions)"
    ),
    grid_description=_CATEGORICAL_K_DESCRIPTION,
    grid=_categorical_k_grid,
    mpmath_fn=_mp_categorical_cdf,
    scipy_name=f"{_CATEGORICAL_SCIPY_NAME}.cdf",
    scipy_fn=_sc_categorical("cdf"),
)

CATEGORICAL_SF = Spec(
    name="categorical_sf",
    description=(
        "Categorical distribution survival function S(k) = P(X > k) = "
        "(w_{k+1} + ... + w_{n-1}) / sum(w)"
    ),
    inputs=("w", "k"),
    tolerance=1e-13,
    tolerance_reason=(
        "The weights and k are exact. A careful method sums the weights after k (positive "
        "terms; no 1 - F, which cancels where S is small) and divides by the sum of all of "
        "them, within a few ulps as for categorical_cdf. 1e-13 as for the other functions. "
        "Results below 2.2e-308 are judged relative to that number (conventions)"
    ),
    grid_description=f"the categorical_cdf grid: {_CATEGORICAL_K_DESCRIPTION}",
    grid=_categorical_k_grid,
    mpmath_fn=_mp_categorical_sf,
    scipy_name=f"{_CATEGORICAL_SCIPY_NAME}.sf",
    scipy_fn=_sc_categorical("sf"),
)

CATEGORICAL_PPF = Spec(
    name="categorical_ppf",
    description="Categorical distribution quantile function: the smallest k >= 0 with F(k) >= q",
    inputs=("w", "q"),
    tolerance=0.0,
    tolerance_reason=(
        "The quantile is a whole number, so the answer is exact or wrong by at least 1. As for "
        "poisson_ppf, every grid q with 0 < q < 1 is at least 1e-9 (relative to t = q for "
        "q <= 1/2, t = 1 - q above, exact for a double q) away from the tail probabilities on "
        "either side of its quantile, so a method that compares tail probabilities within the "
        "cdf/sf tolerance (1e-13) of the truth with t, using the sf in the upper half, finds "
        "exactly this k. q = 0 gives 0; q = 1 gives the last category with a positive weight "
        "(the support is finite: no pole)"
    ),
    grid_description=(
        f"{_CATEGORICAL_W_DESCRIPTION} x the gamma_ppf probabilities q (0, 5e-324, 1e-300, "
        "1e-100, 1e-50, 1e-20, 1e-10, 1e-5, 1e-3, 0.01, 0.05, 0.1, 0.25, 0.4, 1/2 - 1e-10, 1/2, "
        "1/2 + 1e-10, 0.6, 0.75, 0.9, 0.95, 0.99, 0.999, 1 - 1e-5, 1 - 1e-10, 1 - 1e-15, 1), "
        "leaving out the points where q is within 1e-9 of a step of the cdf next to its "
        "quantile (where the answer depends on the last bit of q)"
    ),
    grid=_categorical_ppf_grid,
    mpmath_fn=_mp_categorical_ppf,
    scipy_name=f"{_CATEGORICAL_SCIPY_NAME}.ppf",
    scipy_fn=_sc_categorical("ppf"),
)


# --- Dirac distribution (a point mass at v) -------------------------------------

# statrs's Dirac(v): all probability at the one point v. It has a cdf and an sf
# but no density: F(x) = 0 for x < v and 1 for x >= v (right-continuous), and
# S(x) = 1 - F(x). The quantile Q(p) = inf{x : F(x) >= p} is v for every
# 0 < p <= 1, and at p = 0 the lower end of the support, v, as for the other
# bounded distributions (uniform_ppf, triang_ppf). Every value is exact: 0, 1
# or v. SciPy has no point mass of its own; its second opinion is rv_discrete
# with all probability at 0, shifted by loc = v (it compares x - v, rounded,
# with 0; the rounded difference has the exact difference's sign).
# Dirac::new rejects only NaN, so v = +-inf are accepted parameters (statrs's
# own tests construct Dirac(inf)); there F(x) is 0 (v = inf) or 1 (v = -inf)
# for every finite x, and the quantile is v itself, infinite: those quantile
# points are tagged pole by rule, as gamma_ppf's infinite quantile at p = 1.
_DIRAC_V = (
    0.0, 1.0, -1.0, 0.1, 3.0, -5.0, 1e-300, -1e-300, 5e-324, -5e-324, 2.0**-1022,
    1e10, -1e10, 1e308, -1e308, _MAX_DOUBLE, -_MAX_DOUBLE, math.inf, -math.inf,
)  # fmt: skip
# x on both sides of v (the neighbouring doubles and v -+ 1, rounded) and fixed
# points across the whole range; x is finite.
_DIRAC_X_FIXED = (-_MAX_DOUBLE, -1e308, -1.0, -5e-324, 0.0, 5e-324, 1.0, 1e308, _MAX_DOUBLE)


def _dirac_x_grid() -> list[tuple[float, float]]:
    points = set()
    for v in _DIRAC_V:
        near = {v, math.nextafter(v, -math.inf), math.nextafter(v, math.inf), v - 1, v + 1}
        points |= {(v, x) for x in near | set(_DIRAC_X_FIXED) if math.isfinite(x)}
    return sorted(points)


def _dirac_ppf_grid() -> list[tuple[float, float]]:
    # The gamma_ppf probabilities, 0 and 1 included.
    ps = sorted({p for _, p in _gamma_ppf_grid()})
    return [(v, p) for v in _DIRAC_V for p in ps]


def _dirac_ppf_tags(v: float, p: float) -> list[str]:
    # The quantile is v: infinite where v is.
    return [POLE] if math.isinf(v) else []


def _mp_dirac_cdf(v: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    """F(x) = 1 for x >= v, 0 for x < v."""
    return mpmath.mpf(1) if x >= v else mpmath.mpf(0)


def _mp_dirac_sf(v: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    """S(x) = P(X > x) = 1 for x < v, 0 for x >= v."""
    return mpmath.mpf(1) if x < v else mpmath.mpf(0)


def _mp_dirac_ppf(v: mpmath.mpf, p: mpmath.mpf) -> mpmath.mpf:
    """Q(p) = v for 0 <= p <= 1 (called for finite v only: an infinite v is a
    pole)."""
    return +v


def _sc_dirac(method: str):
    def call(v: float, x: float) -> float:
        point_mass = st.rv_discrete(values=([0], [1.0]))
        with np.errstate(all="ignore"):  # x - v overflows for v, x of opposite sign
            return float(getattr(point_mass, method)(x, loc=v))

    return call


_DIRAC_SCIPY_NAME = "scipy.stats.rv_discrete(values=([0], [1])) with loc=v"
_DIRAC_V_DESCRIPTION = (
    "v in {0, 1, -1, 0.1, 3, -5, 1e-300, -1e-300, 5e-324, -5e-324, 2^-1022, 1e10, -1e10, 1e308, "
    "-1e308, 1.7976931348623157e308, -1.7976931348623157e308, inf, -inf} (statrs accepts every "
    "v but NaN)"
)
_DIRAC_X_DESCRIPTION = (
    f"{_DIRAC_V_DESCRIPTION} x x in {{v, the doubles next to v, v - 1 and v + 1 (rounded)}} and "
    "x = -1.7976931348623157e308, -1e308, -1, -5e-324, 0, 5e-324, 1, 1e308, "
    "1.7976931348623157e308, kept where x is finite"
)
_DIRAC_CDF_REASON = (
    "Every value is exactly 0 or 1, decided by comparing x with v, which a double comparison "
    "does exactly: a careful method has no error at all, so the tolerance is 0"
)

DIRAC_CDF = Spec(
    name="dirac_cdf",
    description="Dirac (point mass at v) cumulative distribution function: 1 for x >= v, else 0",
    inputs=("v", "x"),
    tolerance=0.0,
    tolerance_reason=_DIRAC_CDF_REASON,
    grid_description=_DIRAC_X_DESCRIPTION,
    grid=_dirac_x_grid,
    mpmath_fn=_mp_dirac_cdf,
    scipy_name=f"{_DIRAC_SCIPY_NAME}.cdf",
    scipy_fn=_sc_dirac("cdf"),
)

DIRAC_SF = Spec(
    name="dirac_sf",
    description="Dirac (point mass at v) survival function P(X > x): 1 for x < v, else 0",
    inputs=("v", "x"),
    tolerance=0.0,
    tolerance_reason=_DIRAC_CDF_REASON,
    grid_description=f"the dirac_cdf grid: {_DIRAC_X_DESCRIPTION}",
    grid=_dirac_x_grid,
    mpmath_fn=_mp_dirac_sf,
    scipy_name=f"{_DIRAC_SCIPY_NAME}.sf",
    scipy_fn=_sc_dirac("sf"),
)

DIRAC_PPF = Spec(
    name="dirac_ppf",
    description="Dirac (point mass at v) quantile function: v for every 0 <= p <= 1",
    inputs=("v", "p"),
    tolerance=0.0,
    tolerance_reason=(
        "The quantile inf{x : F(x) >= p} is v itself for 0 < p <= 1, and v (the lower end of "
        "the support) at p = 0: returning v is exact, so the tolerance is 0"
    ),
    grid_description=(
        f"{_DIRAC_V_DESCRIPTION} x the gamma_ppf probabilities (p = 0, 5e-324, 1e-300, "
        "1e-100, 1e-50, 1e-20, 1e-10, 1e-5, 1e-3, 0.01, 0.05, 0.1, 0.25, 0.4, 1/2 - 1e-10, 1/2, "
        "1/2 + 1e-10, 0.6, 0.75, 0.9, 0.95, 0.99, 0.999, 1 - 1e-5, 1 - 1e-10, 1 - 1e-15 and 1); "
        "the quantile is v at every p, p = 0 and 1 included; it is infinite, and tagged pole, "
        "exactly where v = +-inf"
    ),
    grid=_dirac_ppf_grid,
    mpmath_fn=_mp_dirac_ppf,
    scipy_name=f"{_DIRAC_SCIPY_NAME}.ppf",
    scipy_fn=_sc_dirac("ppf"),
    input_tags=_dirac_ppf_tags,
)


# --- Empirical distribution (the empirical cdf of a fixed sample) ---------------

# statrs's Empirical, built from a sample s of n values (Empirical::from_iter;
# NaN values are dropped by `add`, so no sample here holds one): every value
# carries probability 1/n, ties add up. F(x) = #{i : s_i <= x} / n,
# S(x) = P(X > x) = #{i : s_i > x} / n, and the quantile Q(p) =
# inf{x : F(x) >= p} is the k-th smallest value with k the smallest whole
# number with k / n >= p, for 0 < p <= 1; at p = 0 the lower end of the
# support, the smallest value, as for the other bounded distributions
# (uniform_ppf, dirac_ppf). Every value is a count over n or a sample value,
# found by comparing doubles (exact) and counting, so the routes are exact
# fractions rounded once. statrs accepts infinite values (only NaN is
# dropped); a quantile that is an infinite value is tagged pole, as in
# dirac_ppf. -0 and 0 are one value (they compare equal). The samples: the
# ones in statrs's own tests and examples, ties, decimals, signed zeros, a
# scrambled sample of 20 exact decimals (the ttest_1samp pattern), subnormal
# and tiny values, values 1e600 apart, values a few ulps apart, values next to
# the largest double, and samples with -inf or +inf. Sizes stay at n <= 20
# (expected lists are listed value by value).
_EMPIRICAL_S: tuple[tuple[float, ...], ...] = (
    (5.0, 10.0),
    (2.0, 2.0, 5.0, 10.0),
    (0.0, 5.0, 10.0),
    (0.0,),
    (3.0, 3.0, 3.0),
    (21.3, 38.4, 12.7, 41.6),
    (0.1, 0.2, 0.3),
    (-3.5, -1.25, 0.0, 0.0, 2.75),
    (-0.0, 0.0, 1.0),
    tuple(float(i) for i in range(1, 11)),
    tuple(((7919 * i) % 1000 - 500) / 1000 for i in range(20)),
    (1e-300, 2e-300),
    (5e-324, 1e-320),
    (-1e300, 1e300),
    (1e10, 10000000001.0),
    (1.0, 1.0000000000000002),
    (1e308, _MAX_DOUBLE),
    (-_MAX_DOUBLE, -1e308),
    (-_MAX_DOUBLE, _MAX_DOUBLE),
    (-math.inf, *(float(i) for i in range(1, 10))),
    (0.0, 1.0, math.inf),
)
# Fixed x on every sample, as for dirac_cdf; x is finite.
_EMPIRICAL_X_FIXED = (-_MAX_DOUBLE, -1e308, -1.0, -5e-324, 0.0, 5e-324, 1.0, 1e308, _MAX_DOUBLE)


def _empirical_x_grid() -> list[tuple[tuple[float, ...], float]]:
    points = []
    for s in _EMPIRICAL_S:
        values = sorted({v for v in s if math.isfinite(v)})
        xs = set(_EMPIRICAL_X_FIXED)
        for v in values:
            xs |= {v, math.nextafter(v, -math.inf), math.nextafter(v, math.inf)}
        # Halfway between neighbouring values (rounded; halved first so that
        # the sum cannot overflow).
        xs |= {a / 2 + b / 2 for a, b in itertools.pairwise(values)}
        # -0.0 and 0.0 are one x; keep one of them (0.0).
        xs = {0.0 if x == 0 else x for x in xs if math.isfinite(x)}
        points.extend((s, x) for x in sorted(xs))
    return points


def empirical_exact(s, x) -> tuple[Fraction, Fraction]:
    """F(x) and S(x) = P(X > x) as exact fractions: the number of values <= x
    and > x (double comparisons, exact; infinities included) over n."""
    values = [float(v) for v in s]
    xx = float(x)
    if not values or any(math.isnan(v) for v in values) or math.isnan(xx):
        raise ValueError(f"empirical: invalid sample {s} or x {x}")
    n = len(values)
    below = sum(1 for v in values if v <= xx)
    return Fraction(below, n), Fraction(n - below, n)


def _mp_empirical_cdf(s: list[mpmath.mpf], x: mpmath.mpf) -> mpmath.mpf:
    return _mp_frac(empirical_exact(s, x)[0])


def _mp_empirical_sf(s: list[mpmath.mpf], x: mpmath.mpf) -> mpmath.mpf:
    return _mp_frac(empirical_exact(s, x)[1])


# As for categorical_ppf: every grid p with 0 < p < 1 must lie at least this
# far (relative to t = p for p <= 1/2, 1 - p above) from the steps j / n of the
# cdf.
EMPIRICAL_PPF_MARGIN = CATEGORICAL_PPF_MARGIN


def empirical_quantile(s, level) -> float:
    """Q(p): the smallest value for p = 0; else the k-th smallest value with k
    the smallest whole number with k / n >= p (exact fractions)."""
    values = sorted(float(v) for v in s)
    q = Fraction(float(level))
    if not 0 <= q <= 1:
        raise ValueError(f"empirical_ppf: p = {level} outside [0, 1]")
    if q == 0:
        return values[0]
    n = len(values)
    k = next(k for k in range(1, n + 1) if Fraction(k, n) >= q)
    return values[k - 1]


def empirical_ppf_on_step(s, level: float) -> bool:
    """True if 0 < level < 1 lies within EMPIRICAL_PPF_MARGIN of a step j / n
    (0 < j < n) of the cdf."""
    if level in (0.0, 1.0):
        return False
    q = Fraction(level)
    t = q if q <= Fraction(1, 2) else 1 - q
    n = len(s)
    for j in range(1, n):
        step = Fraction(j, n)
        tail = step if q <= Fraction(1, 2) else 1 - step
        if abs(tail - t) < EMPIRICAL_PPF_MARGIN * t:
            return True
    return False


def _empirical_ppf_tags(s: tuple[float, ...], p: float) -> list[str]:
    # The quantile is a sample value: infinite where that value is.
    return [POLE] if math.isinf(empirical_quantile(s, p)) else []


def _mp_empirical_ppf(s: list[mpmath.mpf], level: mpmath.mpf) -> mpmath.mpf:
    """Q(p) (called for finite quantiles only: an infinite one is a pole).
    Refuses a point closer than EMPIRICAL_PPF_MARGIN to a step of the cdf."""
    if empirical_ppf_on_step(s, float(level)):
        raise ArithmeticError(f"empirical_ppf({s}, {level}): within the margin of a step")
    return mpmath.mpf(empirical_quantile(s, level))


def _empirical_ppf_grid() -> list[tuple[tuple[float, ...], float]]:
    # The gamma_ppf probabilities, 0 and 1 included, leaving out the points
    # within the margin of a step (as for categorical_ppf).
    levels = sorted({level for _, level in _gamma_ppf_grid()})
    return [
        (s, level) for s in _EMPIRICAL_S for level in levels if not empirical_ppf_on_step(s, level)
    ]


def _sc_empirical(method: str):
    """SciPy's ecdf (cdf, sf); it refuses infinite values, so NaN there."""

    def call(s: list[float], x: float) -> float:
        if not all(math.isfinite(v) for v in s):
            return math.nan
        with np.errstate(all="ignore"):  # its interpolant takes nextafter of each value
            return float(getattr(st.ecdf(np.asarray(s, dtype=float)), method).evaluate(x))

    return call


def _sc_empirical_ppf(s: list[float], level: float) -> float:
    return float(np.quantile(np.asarray(s, dtype=float), level, method="inverted_cdf"))


_EMPIRICAL_S_DESCRIPTION = (
    "21 samples s: (5, 10), (2, 2, 5, 10), (0, 5, 10), (0), (3, 3, 3), (21.3, 38.4, 12.7, 41.6), "
    "(0.1, 0.2, 0.3), (-3.5, -1.25, 0, 0, 2.75), (-0, 0, 1), (1, 2, ..., 10), the 20 values "
    "((7919 i) mod 1000 - 500) / 1000 for i = 0..19, (1e-300, 2e-300), (5e-324, 1e-320), "
    "(-1e300, 1e300), (1e10, 1e10 + 1), (1, 1 + 2^-52), (1e308, M), (-M, -1e308), (-M, M), "
    "(-inf, 1, 2, ..., 9) and (0, 1, inf), with M = 1.7976931348623157e308 the largest double "
    "(statrs accepts every value but NaN)"
)
_EMPIRICAL_X_DESCRIPTION = (
    f"{_EMPIRICAL_S_DESCRIPTION} x x in {{each finite value, the doubles next to it, halfway "
    "between neighbouring values (rounded)} and x = -M, -1e308, -1, -5e-324, 0, 5e-324, 1, "
    "1e308, M, kept where x is finite"
)
_EMPIRICAL_CDF_REASON = (
    "The value is a whole count over n (n <= 20), both exact doubles: a careful method compares "
    "x with each value (exact) and divides once, within half an ulp. 1e-13 as for the other "
    "functions (categorical_cdf)"
)

EMPIRICAL_CDF = Spec(
    name="empirical_cdf",
    description="Empirical distribution of a sample s: cdf #{i : s_i <= x} / n",
    inputs=("s", "x"),
    tolerance=1e-13,
    tolerance_reason=_EMPIRICAL_CDF_REASON,
    grid_description=_EMPIRICAL_X_DESCRIPTION,
    grid=_empirical_x_grid,
    mpmath_fn=_mp_empirical_cdf,
    scipy_name="scipy.stats.ecdf(s).cdf.evaluate(x) (NaN where s holds an infinity, which it refuses)",
    scipy_fn=_sc_empirical("cdf"),
)

EMPIRICAL_SF = Spec(
    name="empirical_sf",
    description="Empirical distribution of a sample s: survival function P(X > x) = #{i : s_i > x} / n",
    inputs=("s", "x"),
    tolerance=1e-13,
    tolerance_reason=(
        f"{_EMPIRICAL_CDF_REASON}; the count of values above x is exact, so there is no 1 - F"
    ),
    grid_description=f"the empirical_cdf grid: {_EMPIRICAL_X_DESCRIPTION}",
    grid=_empirical_x_grid,
    mpmath_fn=_mp_empirical_sf,
    scipy_name="scipy.stats.ecdf(s).sf.evaluate(x) (NaN where s holds an infinity, which it refuses)",
    scipy_fn=_sc_empirical("sf"),
)

EMPIRICAL_PPF = Spec(
    name="empirical_ppf",
    description=(
        "Empirical distribution of a sample s: quantile inf{x : F(x) >= p}, the k-th smallest "
        "value with k the smallest whole number with k / n >= p"
    ),
    inputs=("s", "p"),
    tolerance=0.0,
    tolerance_reason=(
        "The quantile is one of the sample values, an exact double, so the answer is exact or "
        "wrong. As for categorical_ppf, every grid p with 0 < p < 1 is at least 1e-9 (relative "
        "to t = p for p <= 1/2, t = 1 - p above) away from every step j / n of the cdf, so a "
        "method that compares p with the counts over n within the cdf tolerance finds exactly "
        "this value. p = 0 gives the smallest value and p = 1 the largest (the support is "
        "finite)"
    ),
    grid_description=(
        f"{_EMPIRICAL_S_DESCRIPTION} x the gamma_ppf probabilities p (0, 5e-324, 1e-300, "
        "1e-100, 1e-50, 1e-20, 1e-10, 1e-5, 1e-3, 0.01, 0.05, 0.1, 0.25, 0.4, 1/2 - 1e-10, 1/2, "
        "1/2 + 1e-10, 0.6, 0.75, 0.9, 0.95, 0.99, 0.999, 1 - 1e-5, 1 - 1e-10, 1 - 1e-15, 1), "
        "leaving out the points where p is within 1e-9 of a step j / n of the cdf; the quantile "
        "is tagged pole exactly where it is an infinite value"
    ),
    grid=_empirical_ppf_grid,
    mpmath_fn=_mp_empirical_ppf,
    scipy_name="numpy.quantile(s, p, method='inverted_cdf')",
    scipy_fn=_sc_empirical_ppf,
    input_tags=_empirical_ppf_tags,
)


# --- Multinomial distribution (n trials over k categories) ----------------------

# statrs's Multinomial(w, n), w unnormalised weights (k >= 2 finite w_i >= 0,
# sum S > 0), and SciPy's multinomial with p = w / sum(w): the probability of
# the count vector x (x_i >= 0) is
#   pmf(x) = n! / (x_1! ... x_k!) prod (w_i / S)^x_i   where x_1 + ... + x_k = n,
# and 0 where the counts do not add up to n, or a count is positive in a
# category of weight 0 (log pmf = log 0 = -inf there, tagged pole). statrs has
# only `pmf` and `ln_pmf` for it (no cdf: the support is a set of vectors), and
# closed-form `mean` and `variance` (not checked, as for every distribution).
# The weight vectors: statrs's own tests and examples, equal weights (exact and
# thirds), a zero weight, ten categories, a weight 1e-20 next to 1 (the
# normalised p rounds to 1), tiny, subnormal and huge weights, a ratio below the
# smallest double (1e-200 next to 1e200), and weights whose sum overflows. Trial counts from 0 to 1e8 (as binom_pmf). The count vectors:
# the mean n w_i / S rounded to whole counts that add up to n (largest
# remainders first), the same with 1, 3 and 10 standard deviations moved from
# the category with the most trials to another one, all n trials in the first
# or in the last category, and the mean with one extra trial (off the support).
_MULTINOMIAL_W: tuple[tuple[float, ...], ...] = (
    (0.3, 0.7),
    (0.1, 0.3, 0.6),
    (0.15, 0.35, 0.3, 0.2),
    (0.5, 0.5),
    (1.0, 1.0, 1.0, 1.0),
    (1.0, 1.0, 1.0),
    (0.0, 1.0, 2.0),
    (1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0),
    (1.0, 1e-20),
    (1e-300, 1.0),
    (1e-200, 1e200),
    (5e-324, 5e-324),
    (1e300, 1e300, 1e300),
    (1e308, 1e308),
    (_MAX_DOUBLE, 1.0, _MAX_DOUBLE),
)
_MULTINOMIAL_N = (0, 1, 2, 5, 10, 20, 100, 171, 1000, 10_000, 1_000_000, 100_000_000)
_MULTINOMIAL_J = (1, 3, 10)
# Counts whose sum passes the largest u64 (2^64): 2^63 + 2^63 wraps to 0 = n.
# Off the support (the true sum is 2^64, not 0), so the pmf is 0.
_MULTINOMIAL_WRAP = ((1.0, 1.0), 0.0, (9223372036854775808.0, 9223372036854775808.0))


def _multinomial_weights(w) -> list[Fraction]:
    """The weights as exact fractions (k >= 2 finite doubles >= 0, sum > 0)."""
    weights = [Fraction(float(v)) for v in w]
    if len(weights) < 2 or any(v < 0 for v in weights) or sum(weights) == 0:
        raise ValueError(f"multinomial: invalid weights {w}")
    return weights


def _multinomial_counts(w, n, x) -> tuple[int, list[int]]:
    """n and x as Python integers (whole-number doubles >= 0, one count per
    weight)."""
    nn, xs = int(n), [int(v) for v in x]
    if nn != n or nn < 0 or any(c != v or c < 0 for c, v in zip(xs, x, strict=True)):
        raise ValueError(f"multinomial: counts {n}, {x} are not whole numbers >= 0")
    if len(xs) != len(w):
        raise ValueError(f"multinomial: {len(x)} counts for {len(w)} weights")
    return nn, xs


def _multinomial_mean_counts(w: tuple[float, ...], n: int) -> list[int]:
    """The mean n w_i / S rounded down, then the remaining trials one each to the
    categories with the largest remainders (the first on ties): whole counts
    that add up to n."""
    weights = _multinomial_weights(w)
    total = sum(weights)
    exact = [n * v / total for v in weights]
    counts = [math.floor(e) for e in exact]
    order = sorted(range(len(w)), key=lambda i: (counts[i] - exact[i], i))
    for i in order[: n - sum(counts)]:
        counts[i] += 1
    return counts


def _multinomial_grid() -> list[tuple[tuple[float, ...], float, tuple[float, ...]]]:
    points = []
    for w in _MULTINOMIAL_W:
        weights = _multinomial_weights(w)
        total = sum(weights)
        k = len(w)
        for n in _MULTINOMIAL_N:
            mean = _multinomial_mean_counts(w, n)
            xs = {tuple(mean)}
            # Trials moved from the category with the most (the first of them) to
            # the last other category with a positive weight; the standard
            # deviation is that of the first one's count.
            a = mean.index(max(mean))
            b = max(i for i in range(k) if i != a and weights[i] > 0)
            p = weights[a] / total
            sd = math.sqrt(n * p * (1 - p))
            for j in _MULTINOMIAL_J:
                d = math.floor(j * sd)
                if 0 < d <= mean[a]:
                    moved = list(mean)
                    moved[a] -= d
                    moved[b] += d
                    xs.add(tuple(moved))
            for i in (0, k - 1):
                xs.add(tuple(n if c == i else 0 for c in range(k)))
            extra = list(mean)
            extra[a] += 1
            xs.add(tuple(extra))
            points.extend((w, float(n), tuple(float(c) for c in x)) for x in sorted(xs))
    points.append(_MULTINOMIAL_WRAP)
    return points


def multinomial_on_support(w, n, x) -> bool:
    """True where the pmf is positive: the counts add up to n and every positive
    count is in a category with a positive weight."""
    weights = _multinomial_weights(w)
    nn, xs = _multinomial_counts(w, n, x)
    return sum(xs) == nn and all(v > 0 for v, c in zip(weights, xs, strict=True) if c > 0)


def _multinomial_logpmf_tags(w: tuple[float, ...], n: float, x: tuple[float, ...]) -> list[str]:
    # log pmf = log 0 = -inf off the support: a pole of the logarithm, as for
    # categorical_logpmf.
    return [] if multinomial_on_support(w, n, x) else [POLE]


def _mp_multinomial_logpmf(w: list[mpmath.mpf], n: mpmath.mpf, x: list[mpmath.mpf]) -> mpmath.mpf:
    """log pmf = log n! - sum log x_i! + sum over x_i > 0 of x_i log(w_i / S).

    The log-factorials reach 1.7e9 (n = 1e8) and the sum cancels to about -20
    near the mean; 100 extra bits keep far more than the working precision.
    Each log(w_i / S) is the log of the exact ratio where it is at most 1/2, and
    log1p(-(S - w_i) / S) above, with S - w_i the exact sum of the other weights
    (so a ratio next to 1, as 1 / (1 + 1e-20), keeps its digits)."""
    weights = [Fraction(float(v)) for v in w]
    if not multinomial_on_support(w, n, x):
        raise ValueError(f"multinomial_logpmf({w}, {n}, {x}): log 0, tagged pole")
    nn, xs = _multinomial_counts(w, n, x)
    total = sum(weights)
    with mpmath.extraprec(100):
        terms = [mpmath.loggamma(nn + 1)]
        for v, c in zip(weights, xs, strict=True):
            if c == 0:
                continue
            ratio = v / total
            if ratio <= Fraction(1, 2):
                log_ratio = mpmath.log(_mp_frac(ratio))
            else:
                log_ratio = mpmath.log1p(-_mp_frac(1 - ratio))
            terms.extend((-mpmath.loggamma(c + 1), c * log_ratio))
        return mpmath.fsum(terms)


def _mp_multinomial_pmf(w: list[mpmath.mpf], n: mpmath.mpf, x: list[mpmath.mpf]) -> mpmath.mpf:
    """exp(log pmf), 0 off the support."""
    if not multinomial_on_support(w, n, x):
        return mpmath.mpf(0)
    with mpmath.extraprec(100):
        return mpmath.exp(_mp_multinomial_logpmf(w, n, x))


def _sc_multinomial(method: str, w: list[float], n: float, x: list[float]) -> float:
    """SciPy's multinomial with p = w / sum(w) in double arithmetic; NaN where
    that sum overflows (the probabilities are then not a distribution)."""
    weights = np.asarray(w, dtype=float)
    total = weights.sum()
    if not math.isfinite(total):
        return math.nan
    counts = np.asarray([int(c) for c in x], dtype=np.uint64)
    return float(getattr(st.multinomial, method)(counts, int(n), weights / total))


_MULTINOMIAL_SCIPY_NAME = "scipy.stats.multinomial(n, w / sum(w))"
_MULTINOMIAL_DESCRIPTION = (
    "15 weight vectors w: (0.3, 0.7), (0.1, 0.3, 0.6), (0.15, 0.35, 0.3, 0.2), (0.5, 0.5), "
    "(1, 1, 1, 1), (1, 1, 1), (0, 1, 2), (1, 2, ..., 10), (1, 1e-20), (1e-300, 1), "
    "(1e-200, 1e200) (whose ratio 1e-400 is below the smallest double), (5e-324, 5e-324), (1e300, 1e300, 1e300), (1e308, 1e308) and (M, 1, M) with M the "
    "largest double (the last two sums are above the largest double) x n in {0, 1, 2, 5, 10, "
    "20, 100, 171, 1e3, 1e4, 1e6, 1e8} x count vectors x: the mean n w_i / sum(w) rounded to "
    "whole counts adding up to n (largest remainders first), the same with floor(j sd) trials "
    "moved from the category with the most trials to the last other category with a positive "
    "weight for j in {1, 3, 10} (sd the standard deviation of the first one's count), all n "
    "trials in the first or in the last category, and the mean with one extra trial (off the "
    "support); plus w = (1, 1), n = 0, x = (2^63, 2^63), whose counts add up to 2^64, which "
    "wraps to 0 in u64 arithmetic"
)
_MULTINOMIAL_CAREFUL = (
    "A careful method forms log pmf to within a few ulps of itself (Loader's saddle-point form "
    "for the binomial, extended to k categories: log pmf = stirlerr(n) + log(2 pi n) / 2 - "
    "sum over x_i > 0 of (bd0(x_i, n p_i) + stirlerr(x_i) + log(2 pi x_i) / 2) - n times the "
    "sum of p_i over x_i = 0, with every deviance bd0 >= 0, so the large terms do not cancel; "
    "bd0(x, M) = x log(x / M) + M - x from its series in (x - M) / (x + M) where that is "
    "below 1/2 in size, its leading term (x - M)^2 / (x + M) in double-double arithmetic, and "
    "n p_i = n w_i / S formed in double-double arithmetic from the exact weights, scaled by a "
    "power of 2 so that S cannot overflow (a weight below 2^-1000 of the largest through its "
    "logarithm): within 2 ulps of log pmf at every grid point, tested)"
)

MULTINOMIAL_PMF = Spec(
    name="multinomial_pmf",
    description=(
        "Multinomial distribution probability mass function n! / (x_1! ... x_k!) prod "
        "(w_i / sum(w))^x_i (n trials, unnormalised weights w, counts x adding up to n; 0 off "
        "the support)"
    ),
    inputs=("w", "n", "x"),
    tolerance=2e-13,
    tolerance_reason=(
        "w, n and x are exact. "
        + _MULTINOMIAL_CAREFUL
        + " and exponentiates it, so the relative error is about |log pmf| 2^-53: at most "
        "7.9e-14 at a normal result (|log pmf| <= 708.4), and at most 8.6e-14 on this grid "
        "(tested). 2e-13 as for binom_pmf, "
        "which this is for k = 2. The naive sum log n! - sum log x_i! + sum x_i log p_i loses "
        "about its largest term times 2^-53, and rounding p_i = w_i / S to a double moves the "
        "last sum by up to x_i 1.1e-16 per category. Off the support the value is exactly 0. "
        "Results below 2.2e-308 are judged relative to that number (conventions)"
    ),
    grid_description=_MULTINOMIAL_DESCRIPTION,
    grid=_multinomial_grid,
    mpmath_fn=_mp_multinomial_pmf,
    scipy_name=f"{_MULTINOMIAL_SCIPY_NAME}.pmf(x) (NaN where sum(w) overflows)",
    scipy_fn=lambda w, n, x: _sc_multinomial("pmf", w, n, x),
)

MULTINOMIAL_LOGPMF = Spec(
    name="multinomial_logpmf",
    description=(
        "Multinomial distribution log probability mass function log n! - sum log x_i! + "
        "sum x_i log(w_i / sum(w))"
    ),
    inputs=("w", "n", "x"),
    tolerance=1e-13,
    tolerance_reason=(
        "w, n and x are exact. "
        + _MULTINOMIAL_CAREFUL
        + ". The value is near 0 only where nearly all the probability is on one count "
        "vector: all n trials in a category whose ratio w_i / S is near 1, where the Stirling "
        "terms cancel exactly and the rest is bd0(n, n p_i) plus n times the other ratios, "
        "formed without cancellation. 1e-13 as for the other functions. Off the support the "
        "value is -inf and the point is tagged pole"
    ),
    grid_description=(
        f"the multinomial_pmf grid: {_MULTINOMIAL_DESCRIPTION}; the points off the support "
        "(counts not adding up to n, or a positive count in a category of weight 0) are "
        "tagged pole (log pmf = log 0)"
    ),
    grid=_multinomial_grid,
    mpmath_fn=_mp_multinomial_logpmf,
    scipy_name=f"{_MULTINOMIAL_SCIPY_NAME}.logpmf(x) (NaN where sum(w) overflows)",
    scipy_fn=lambda w, n, x: _sc_multinomial("logpmf", w, n, x),
    input_tags=_multinomial_logpmf_tags,
)


# --- hypothesis tests: one-sample t-test --------------------------------------

# Deterministic samples x_i = loc + z_i with z_i = ((7919 i) mod 1000 - 500) / 1000
# (a fixed scrambled pattern of exact decimals, sd about 0.29; no randomness),
# and the hypothesised mean mu = loc + d, so the statistic t is about
# -d sqrt(n) / 0.29: from 0.003 to 3400 in size.
_TTEST_N = (2, 3, 5, 10, 30, 100)
_TTEST_LOC = (0.0, 10.0)
_TTEST_D = (-30.0, -3.0, -0.3, -0.01, 0.001, 0.1, 1.0, 10.0, 100.0)
# The alternative hypothesis, coded as a number: -1 less, 0 two-sided, 1 greater.
_TTEST_ALTERNATIVES = {-1.0: "less", 0.0: "two-sided", 1.0: "greater"}


def _ttest_sample(n: int, loc: float) -> tuple[float, ...]:
    return tuple(loc + ((7919 * i) % 1000 - 500) / 1000 for i in range(n))


def _mp_ttest_parts(x: list[mpmath.mpf], mu: mpmath.mpf):
    """The exact mean, variance (n - 1 denominator) and statistic t."""
    n = len(x)
    with mpmath.extraprec(60):
        mean = mpmath.fsum(x) / n
        var = mpmath.fsum((v - mean) ** 2 for v in x) / (n - 1)
        t = (mean - mu) / mpmath.sqrt(var / n)
    return mean, var, t


def ttest_condition(x: tuple[float, ...], mu: float, alternative: float) -> tuple:
    """(kappa_t, kappa_p): the relative condition numbers of the statistic and of
    the p-value as a function of t.

    kappa_t bounds |dt / t| per relative perturbation eps of every x_i and mu:
    (mean |x_i| + |mu|) / |mean - mu| from the numerator and
    sum |x_i - mean| |x_i| / ((n - 1) s^2) from the standard deviation.
    kappa_p = |t f(t) / P| with P the p-value's tail (both tails at |t| for the
    two-sided test, whose p-value is 2 sf(|t|)).
    """
    xs = [mpmath.mpf(v) for v in x]
    mu_m = mpmath.mpf(mu)
    n = len(xs)
    mean, var, t = _mp_ttest_parts(xs, mu_m)
    kappa_t = (mpmath.fsum(abs(v) for v in xs) / n + abs(mu_m)) / abs(mean - mu_m)
    kappa_t += mpmath.fsum(abs(v - mean) * abs(v) for v in xs) / ((n - 1) * var)
    df = mpmath.mpf(n - 1)
    if alternative == 0:
        tail = _mp_t_sf(df, abs(t))
    elif alternative > 0:
        tail = _mp_t_sf(df, t)
    else:
        tail = _mp_t_cdf(df, t)
    kappa_p = abs(t * _mp_t_pdf(df, t) / tail)
    return kappa_t, kappa_p


def ttest_rounding_bound(x: tuple[float, ...], mu: float, alternative: float) -> float:
    """What a careful double-precision method may lose in the p-value: the statistic
    from sums of n rounded terms is off by up to about (kappa_t + n) 2^-53
    relative, and the p-value by kappa_p times that."""
    kappa_t, kappa_p = ttest_condition(x, mu, alternative)
    return float(max(kappa_p, 1) * (kappa_t + len(x)) * mpmath.mpf(2) ** -53)


def _ttest_grid() -> list[tuple[tuple[float, ...], float, float]]:
    points = []
    for n in _TTEST_N:
        for loc in _TTEST_LOC:
            x = _ttest_sample(n, loc)
            for d in _TTEST_D:
                points.extend((x, loc + d, alt) for alt in _TTEST_ALTERNATIVES)
    return points


def _mp_ttest_1samp(x: list[mpmath.mpf], mu: mpmath.mpf, alternative: mpmath.mpf):
    """(t, p) for the one-sample t-test with n - 1 degrees of freedom."""
    _, _, t = _mp_ttest_parts(x, mu)
    df = mpmath.mpf(len(x) - 1)
    if alternative == 0:
        p = 2 * _mp_t_sf(df, abs(t))
    elif alternative > 0:
        p = _mp_t_sf(df, t)
    else:
        p = _mp_t_cdf(df, t)
    return t, p


def _sc_ttest_1samp(x: list[float], mu: float, alternative: float) -> tuple[float, float]:
    r = st.ttest_1samp(x, mu, alternative=_TTEST_ALTERNATIVES[alternative])
    return float(r.statistic), float(r.pvalue)


TTEST_1SAMP = Spec(
    name="ttest_1samp",
    description=(
        "One-sample t-test: statistic t = (mean - mu) / (s / sqrt(n)) and its p-value from "
        "Student's t with n - 1 degrees of freedom; alternative -1 less, 0 two-sided, 1 greater"
    ),
    inputs=("x", "mu", "alternative"),
    outputs=("statistic", "pvalue"),
    tolerance=5e-12,
    tolerance_reason=(
        "For both outputs. The inputs are exact, but t is formed from sums of n rounded terms, "
        "so a careful method is off by up to about (kappa_t + n) 2^-53, kappa_t being t's "
        "relative condition number in the data and mu (ttest_condition); the p-value adds the "
        "factor kappa_p = |t f(t) / P| (at most 99 here). The largest bound "
        "max(kappa_p, 1) (kappa_t + n) 2^-53 on this grid is 4.5e-12 (n = 100, loc = 10, "
        "mu = 9.99, where t = 0.017 and kappa_t = 4.0e4: mean - mu cancels); 5e-12 is the "
        "smallest round value above it (tested). SciPy's worst error is 1.7e-12, at that point"
    ),
    grid_description=(
        "samples x_i = loc + ((7919 i) mod 1000 - 500) / 1000, i = 0..n-1, for n in {2, 3, 5, "
        "10, 30, 100} and loc in {0, 10}; mu = loc + d for d in {-30, -3, -0.3, -0.01, 0.001, "
        "0.1, 1, 10, 100}; each with alternative -1 (less), 0 (two-sided) and 1 (greater). |t| "
        "runs from 0.017 to 3410 and the p-value from 4.3e-253 to 1"
    ),
    grid=_ttest_grid,
    mpmath_fn=_mp_ttest_1samp,
    scipy_name="scipy.stats.ttest_1samp",
    scipy_fn=_sc_ttest_1samp,
)

# --- hypothesis tests: chi-squared goodness of fit -------------------------------

# Expected frequencies e_i either equal (total / k, statrs's default) or
# proportional to 1, 2, .., k, and observed counts o_i = round(e_i (1 + delta z_i))
# with the z pattern of the t-test samples; the expected frequencies are then
# rescaled to the counts' sum, as the test requires. The statistic is about
# delta^2 total / 12: from about 1e-5 to 900.
_CHISQ_K = (2, 3, 5, 10, 30)
_CHISQ_TOTAL = (100, 10**4, 10**6)
_CHISQ_DELTA = (0.001, 0.01, 0.03, 0.1)


def _chisquare_grid() -> list[tuple[tuple[float, ...], tuple[float, ...], float]]:
    points = []
    for k in _CHISQ_K:
        z = [((7919 * i) % 1000 - 500) / 1000 for i in range(k)]
        for weights in ([1] * k, list(range(1, k + 1))):
            for total in _CHISQ_TOTAL:
                for delta in _CHISQ_DELTA:
                    e0 = [total * w / sum(weights) for w in weights]
                    obs = tuple(float(round(e * (1 + delta * zi))) for e, zi in zip(e0, z))
                    exp = tuple(sum(obs) * w / sum(weights) for w in weights)
                    if obs == exp:
                        continue  # rounding left the counts at their expectation
                    for ddof in (0.0, 1.0):
                        # A small total can round two deltas to the same counts.
                        if ddof < k - 1 and (obs, exp, ddof) not in points:
                            points.append((obs, exp, ddof))
    return points


def _mp_chisquare(obs: list[mpmath.mpf], exp: list[mpmath.mpf], ddof: mpmath.mpf):
    """(statistic, p-value): sum (o - e)^2 / e and Q(dof / 2, statistic / 2) with
    dof = k - 1 - ddof (the chi-squared survival function, the gamma_sf route)."""
    with mpmath.extraprec(60):
        stat = mpmath.fsum((o - e) ** 2 / e for o, e in zip(obs, exp, strict=True))
        dof = len(obs) - 1 - ddof
        return stat, _mp_gamma_sf(dof / 2, stat / 2)


def chisquare_rounding_bound(obs: tuple, exp: tuple, ddof: float) -> float:
    """max(kappa_p, 1) (kappa_s + k) 2^-53: what a careful method may lose.

    kappa_s = sum |o - e| |o + e| / e / statistic is the statistic's relative
    condition number in the expected frequencies (the counts are exact);
    kappa_p = |x f(x) / Q| is the p-value's in the statistic x."""
    o = [mpmath.mpf(v) for v in obs]
    e = [mpmath.mpf(v) for v in exp]
    stat, _ = _mp_chisquare(o, e, mpmath.mpf(ddof))
    kappa_s = mpmath.fsum(abs(a - b) * abs(a + b) / b for a, b in zip(o, e, strict=True)) / stat
    a = (len(o) - 1 - ddof) / mpmath.mpf(2)
    kappa_p = gamma_sf_condition(a, stat / 2)
    return float(max(kappa_p, 1) * (kappa_s + len(o)) * mpmath.mpf(2) ** -53)


def _sc_chisquare(obs: list[float], exp: list[float], ddof: float) -> tuple[float, float]:
    r = st.chisquare(obs, exp, ddof=int(ddof))
    return float(r.statistic), float(r.pvalue)


CHISQUARE = Spec(
    name="chisquare",
    description=(
        "Chi-squared goodness-of-fit test: statistic sum (o - e)^2 / e over k categories and "
        "its p-value, the chi-squared survival function with k - 1 - ddof degrees of freedom"
    ),
    inputs=("f_obs", "f_exp", "ddof"),
    outputs=("statistic", "pvalue"),
    tolerance=5e-12,
    tolerance_reason=(
        "For both outputs, as for ttest_1samp. The counts are exact and the statistic is a "
        "sum of k positive terms, off by up to about (kappa_s + k) 2^-53 in a careful method, "
        "kappa_s being its relative condition number in the expected frequencies "
        "(chisquare_rounding_bound); the p-value adds kappa_p = |x f(x) / Q|, about half the "
        "statistic in the tail (431 at most where the p-value is a normal double). The largest "
        "bound max(kappa_p, 1) (kappa_s + k) 2^-53 there is 4.2e-12 (k = 30 equal expected "
        "frequencies, total 1e6, delta 0.1, ddof 1: statistic 888, p 6.1e-169); 5e-12 as for "
        "ttest_1samp (tested). P-values that round to 0 (4 points) are exact in any method. "
        "SciPy's worst error is 1.9e-13"
    ),
    grid_description=(
        "k in {2, 3, 5, 10, 30} categories; expected frequencies equal or proportional to 1, 2, "
        "..., k; totals 100, 1e4, 1e6; observed counts round(e_i (1 + delta z_i)) with "
        "z_i = ((7919 i) mod 1000 - 500) / 1000 and delta in {0.001, 0.01, 0.03, 0.1} (skipped "
        "where every count equals its expectation), the expected frequencies rescaled to the "
        "counts' sum; ddof 0 and, where k > 2, 1. Statistic from 1e-3 to 2120, p-value from 0 "
        "to 1"
    ),
    grid=_chisquare_grid,
    mpmath_fn=_mp_chisquare,
    scipy_name="scipy.stats.chisquare",
    scipy_fn=_sc_chisquare,
)

# --- hypothesis tests: one-way analysis of variance -----------------------------

# Groups of the given sizes, all values in one sample x with the sizes as a
# second input; value i (counted over all groups) of group j is
# loc + z_i + delta j, with the t-test pattern z.
_ANOVA_SIZES = ((2, 2), (3, 3, 3), (2, 4, 6, 8, 10), (30, 30, 30))
_ANOVA_LOC = (0.0, 100.0)
_ANOVA_DELTA = (0.001, 0.03, 0.3, 1.0, 3.0, 30.0)


def _f_oneway_grid() -> list[tuple[tuple[float, ...], tuple[float, ...]]]:
    points = []
    for sizes in _ANOVA_SIZES:
        for loc in _ANOVA_LOC:
            for delta in _ANOVA_DELTA:
                x, i = [], 0
                for j, size in enumerate(sizes):
                    for _ in range(size):
                        x.append(loc + ((7919 * i) % 1000 - 500) / 1000 + delta * j)
                        i += 1
                points.append((tuple(x), tuple(float(v) for v in sizes)))
    return points


def _anova_groups(x: list, sizes: list) -> list[list]:
    groups, start = [], 0
    for size in sizes:
        groups.append(x[start : start + int(size)])
        start += int(size)
    return groups


def _mp_anova_parts(x: list[mpmath.mpf], sizes: list[mpmath.mpf]):
    """(ssb, ssw, d1, d2) with 60 extra bits."""
    groups = _anova_groups(x, sizes)
    with mpmath.extraprec(60):
        mean = mpmath.fsum(x) / len(x)
        means = [mpmath.fsum(g) / len(g) for g in groups]
        ssb = mpmath.fsum(len(g) * (m - mean) ** 2 for g, m in zip(groups, means, strict=True))
        ssw = mpmath.fsum((v - m) ** 2 for g, m in zip(groups, means, strict=True) for v in g)
    return ssb, ssw, mpmath.mpf(len(groups) - 1), mpmath.mpf(len(x) - len(groups))


def _mp_f_oneway(x: list[mpmath.mpf], sizes: list[mpmath.mpf]):
    """(F, p-value): F = (ssb / (k - 1)) / (ssw / (N - k)) and the F survival function."""
    ssb, ssw, d1, d2 = _mp_anova_parts(x, sizes)
    with mpmath.extraprec(60):
        f = (ssb / d1) / (ssw / d2)
    return f, _mp_f_sf(d1, d2, f)


def f_oneway_rounding_bound(x: tuple, sizes: tuple) -> float:
    """max(kappa_p, 1) (kappa_F + N) 2^-53: what a careful (two-pass) method may lose.

    kappa_F = kappa_ssb + kappa_ssw bounds F's relative condition number in the
    data: perturbing x_i by eps x_i moves ssw by up to 2 eps |x_i - m_j| |x_i|
    and ssb by up to 2 eps |m_j - m| |x_i| (1 - n_j / N); kappa_p = |F f(F) / Q|.
    """
    xs = [mpmath.mpf(v) for v in x]
    groups = _anova_groups(xs, sizes)
    n = len(xs)
    ssb, ssw, d1, d2 = _mp_anova_parts(xs, [mpmath.mpf(v) for v in sizes])
    mean = mpmath.fsum(xs) / n
    k_ssw = k_ssb = mpmath.mpf(0)
    for g in groups:
        m = mpmath.fsum(g) / len(g)
        k_ssw += mpmath.fsum(2 * abs(v - m) * abs(v) for v in g)
        k_ssb += mpmath.fsum(2 * abs(m - mean) * abs(v) * (1 - mpmath.mpf(len(g)) / n) for v in g)
    kappa_f = k_ssw / ssw + k_ssb / ssb
    f = (ssb / d1) / (ssw / d2)
    kappa_p = f_condition(float(d1), float(d2), float(f), upper=True)
    return float(max(kappa_p, 1) * (kappa_f + n) * mpmath.mpf(2) ** -53)


def _sc_f_oneway(x: list[float], sizes: list[float]) -> tuple[float, float]:
    r = st.f_oneway(*_anova_groups(x, sizes))
    return float(r.statistic), float(r.pvalue)


F_ONEWAY = Spec(
    name="f_oneway",
    description=(
        "One-way analysis of variance: F = (between-group mean square) / (within-group mean "
        "square) for k groups of N values and its p-value, the F survival function with "
        "k - 1 and N - k degrees of freedom; the groups are given as one sample x and their "
        "sizes"
    ),
    inputs=("x", "sizes"),
    outputs=("statistic", "pvalue"),
    tolerance=5e-12,
    tolerance_reason=(
        "For both outputs, as for ttest_1samp. The inputs are exact, but F is formed from sums "
        "of N rounded terms, so a careful (two-pass) method is off by up to about "
        "(kappa_F + N) 2^-53, kappa_F being F's relative condition number in the data "
        "(f_oneway_rounding_bound); the p-value adds kappa_p = |F f(F) / Q|. The largest bound "
        "max(kappa_p, 1) (kappa_F + N) 2^-53 on this grid is 4.2e-12 (three groups of 30 "
        "around 100 with delta 30: F = 3.0e5, kappa_p = 43); 5e-12 as for ttest_1samp "
        "(tested). SciPy's worst error at the points it gets within tolerance is 5.0e-12; it "
        "is off at 4: one statistic (5.1e-12, F = 1.2e5) and four p-values below 1e-52 "
        "(7.4e-12 to 7.5e-11)"
    ),
    grid_description=(
        "group sizes (2, 2), (3, 3, 3), (2, 4, 6, 8, 10), (30, 30, 30); value i (counted over "
        "all groups) of group j is loc + ((7919 i) mod 1000 - 500) / 1000 + delta j for loc in "
        "{0, 100} and delta in {0.001, 0.03, 0.3, 1, 3, 30}; x lists all values and sizes the "
        "group sizes. F from 0.33 to 3.0e5, p-value from 5.8e-168 to 0.72"
    ),
    grid=_f_oneway_grid,
    mpmath_fn=_mp_f_oneway,
    scipy_name="scipy.stats.f_oneway",
    scipy_fn=_sc_f_oneway,
)

# --- hypothesis tests: D'Agostino's skewness test ----------------------------

# Samples x_i = loc + u_i + s u_i^2 (+ an outlier) with u_i the t-test pattern
# ((7919 i) mod 1000 - 500) / 1000: s skews them; an outlier of 50 at the first
# value skews them strongly. Plus exactly symmetric samples, whose sample
# skewness is 0.
_SKEW_N = (8, 10, 20, 50, 100)
_SKEW_S = (-3.0, -0.3, 0.01, 0.3, 3.0)


def _skewtest_samples() -> list[tuple[float, ...]]:
    samples = []
    for n in _SKEW_N:
        u = [((7919 * i) % 1000 - 500) / 1000 for i in range(n)]
        for loc in (0.0, 10.0):
            samples.extend(tuple(loc + v + s * v * v for v in u) for s in _SKEW_S)
            samples.append(tuple(loc + v + (50.0 if i == 0 else 0.0) for i, v in enumerate(u)))
            # Symmetric: the values 1..n shifted to loc (their mean, minus (n + 1) / 2).
            samples.append(tuple(loc + i - (n + 1) / 2 for i in range(1, n + 1)))
    return samples


def _skewtest_grid() -> list[tuple[tuple[float, ...], float]]:
    return [(x, alt) for x in _skewtest_samples() for alt in _TTEST_ALTERNATIVES]


def _mp_skew_root_b1(x: list[mpmath.mpf]) -> mpmath.mpf:
    """The sample skewness m3 / m2^(3/2) with the biased (1/n) central moments."""
    n = len(x)
    mean = mpmath.fsum(x) / n
    m2 = mpmath.fsum((v - mean) ** 2 for v in x) / n
    m3 = mpmath.fsum((v - mean) ** 3 for v in x) / n
    return m3 / m2 ** mpmath.mpf(1.5)


def _mp_skewtest_z(x: list[mpmath.mpf]) -> mpmath.mpf:
    """D'Agostino's transform of the sample skewness to a standard normal z
    (D'Agostino, Belanger and D'Agostino 1990, eqs. 4-9), as in SciPy:
    y = b1 sqrt((n + 1)(n + 3) / (6 (n - 2))), W^2 = -1 + sqrt(2 (beta2 - 1)),
    delta = 1 / sqrt(log W), alpha = sqrt(2 / (W^2 - 1)), z = delta asinh(y / alpha).
    z = 0 for a sample with zero skewness."""
    n = mpmath.mpf(len(x))
    with mpmath.extraprec(60):
        y = _mp_skew_root_b1(x) * mpmath.sqrt((n + 1) * (n + 3) / (6 * (n - 2)))
        beta2 = (
            3 * (n**2 + 27 * n - 70) * (n + 1) * (n + 3) / ((n - 2) * (n + 5) * (n + 7) * (n + 9))
        )
        w2 = -1 + mpmath.sqrt(2 * (beta2 - 1))
        delta = 1 / mpmath.sqrt(mpmath.log(w2) / 2)
        alpha = mpmath.sqrt(2 / (w2 - 1))
        return delta * mpmath.asinh(y / alpha)


def _mp_norm_tail(z: mpmath.mpf, alternative: float) -> mpmath.mpf:
    """The p-value of a standard normal z: 2 Q(|z|), Q(z) or Phi(z)."""
    if alternative == 0:
        return mpmath.erfc(abs(z) / mpmath.sqrt(2))
    if alternative > 0:
        return mpmath.erfc(z / mpmath.sqrt(2)) / 2
    return mpmath.erfc(-z / mpmath.sqrt(2)) / 2


def _mp_skewtest(x: list[mpmath.mpf], alternative: mpmath.mpf):
    z = _mp_skewtest_z(x)
    return z, _mp_norm_tail(z, alternative)


def skewtest_rounding_bound(x: tuple[float, ...], alternative: float) -> float:
    """max(kappa_p, 1) (kappa_z + n) 2^-53: what a careful method may lose.

    kappa_z = kappa_b1 times the asinh step's |u / (sqrt(1 + u^2) asinh u)| <= 1
    (u = y / alpha), with kappa_b1 = sum |x_i d b1 / d x_i| / |b1| from
    d m2 / d x_i = 2 d_i / n and d m3 / d x_i = 3 (d_i^2 - m2) / n (d = x - mean);
    kappa_p = |z phi(z) / P|."""
    xs = [mpmath.mpf(v) for v in x]
    n = len(xs)
    mean = mpmath.fsum(xs) / n
    d = [v - mean for v in xs]
    m2 = mpmath.fsum(v**2 for v in d) / n
    m3 = mpmath.fsum(v**3 for v in d) / n
    if m3 == 0:
        return 0.0  # the symmetric samples: exact in double arithmetic (see the tolerance reason)
    b1 = m3 / m2 ** mpmath.mpf(1.5)
    grads = [(3 * (di**2 - m2) / n) / m2**1.5 - 1.5 * m3 / m2**2.5 * (2 * di / n) for di in d]
    kappa_b1 = mpmath.fsum(abs(v * g) for v, g in zip(xs, grads, strict=True)) / abs(b1)
    z = _mp_skewtest_z(xs)
    nn = mpmath.mpf(n)
    y = b1 * mpmath.sqrt((nn + 1) * (nn + 3) / (6 * (nn - 2)))
    beta2 = (
        3
        * (nn**2 + 27 * nn - 70)
        * (nn + 1)
        * (nn + 3)
        / ((nn - 2) * (nn + 5) * (nn + 7) * (nn + 9))
    )
    w2 = -1 + mpmath.sqrt(2 * (beta2 - 1))
    u = y / mpmath.sqrt(2 / (w2 - 1))
    kappa_z = kappa_b1 * abs(u / (mpmath.sqrt(1 + u * u) * mpmath.asinh(u)))
    pdf = mpmath.npdf(z)
    kappa_p = abs(z * pdf / _mp_norm_tail(z, alternative)) * (1 if alternative != 0 else 2)
    return float(max(kappa_p, 1) * (kappa_z + n) * mpmath.mpf(2) ** -53)


def _sc_skewtest(x: list[float], alternative: float) -> tuple[float, float]:
    r = st.skewtest(x, alternative=_TTEST_ALTERNATIVES[alternative])
    return float(r.statistic), float(r.pvalue)


SKEWTEST = Spec(
    name="skewtest",
    description=(
        "D'Agostino's skewness test: z from the sample skewness and its p-value from the "
        "standard normal; alternative -1 less, 0 two-sided, 1 greater"
    ),
    inputs=("x", "alternative"),
    outputs=("statistic", "pvalue"),
    tolerance=2e-12,
    tolerance_reason=(
        "For both outputs, by the rule of ttest_1samp. The skewness b1 = m3 / m2^(3/2) is "
        "formed from sums of n rounded terms, so a careful method is off by up to about "
        "(kappa_z + n) 2^-53, kappa_z being z's relative condition number in the data "
        "(skewtest_rounding_bound); the p-value adds kappa_p = |z phi(z) / P|. The largest "
        "bound max(kappa_p, 1) (kappa_z + n) 2^-53 on this grid is 1.6e-12 (n = 100 with an "
        "outlier, z = 12.1); 2e-12 is the smallest round value above it (tested). For the "
        "exactly symmetric samples every operation in the moments is exact in double "
        "arithmetic, so a careful method returns z = 0 exactly (tested). SciPy's worst error "
        "is 1.5e-12 except at those symmetric samples, where it returns z = 1.01 to 1.04 "
        "instead of 0"
    ),
    grid_description=(
        "samples of n in {8, 10, 20, 50, 100} values: loc + u_i + s u_i^2 with "
        "u_i = ((7919 i) mod 1000 - 500) / 1000, loc in {0, 10} and s in {-3, -0.3, 0.01, 0.3, "
        "3}; loc + u_i plus 50 at i = 0 (an outlier); and the exactly symmetric loc + i - "
        "(n + 1) / 2, i = 1..n; each with alternative -1 (less), 0 (two-sided) and 1 "
        "(greater). |z| from 0 to 12.1, p-value from 4.3e-34 to 1"
    ),
    grid=_skewtest_grid,
    mpmath_fn=_mp_skewtest,
    scipy_name="scipy.stats.skewtest",
    scipy_fn=_sc_skewtest,
)

# --- hypothesis tests: Mann-Whitney U test -------------------------------------

# Two samples from the distinct integers v_i = (7919 i) mod 1000: x is v_0..v_{n1-1}
# shifted by d, y is the next n2. Half-integer shifts keep every value distinct (the
# exact method needs that); the tied samples round v_i down to a multiple of 200 and
# shift by multiples of 200, so values repeat within and across the samples.
# method: 0 automatic, 1 exact, 2 asymptotic with and 3 without the continuity
# correction. The exact sizes keep statrs's enumeration of all C(n1 + n2, min(n1, n2))
# splits below 3.2 million.
_MWU_EXACT_SIZES = ((3, 6), (6, 3), (4, 5), (5, 4), (8, 8), (8, 20), (20, 8))
_MWU_LARGE_SIZES = ((9, 9), (10, 25), (25, 10))
_MWU_TIED_SIZES = ((4, 5), (8, 8), (10, 25))
_MWU_SHIFTS = (-1000.5, -200.5, 0.5, 150.5, 1000.5)
_MWU_TIED_SHIFTS = (-1000.0, -200.0, 0.0, 200.0, 1000.0)
_MWU_METHODS = {0.0: "auto", 1.0: "exact", 2.0: "asymptotic", 3.0: "asymptotic"}


def _mwu_samples(n1: int, n2: int, shift: float, tied: bool):
    v = [(7919 * i) % 1000 for i in range(n1 + n2)]
    if tied:
        v = [200 * (w // 200) for w in v]
    return tuple(float(w) + shift for w in v[:n1]), tuple(float(w) for w in v[n1:])


def _mwu_grid() -> list[tuple[tuple[float, ...], tuple[float, ...], float, float]]:
    grid = []
    for sizes, shifts, tied, methods in (
        (_MWU_EXACT_SIZES, _MWU_SHIFTS, False, (0.0, 1.0, 2.0, 3.0)),
        (_MWU_LARGE_SIZES, _MWU_SHIFTS, False, (0.0, 2.0, 3.0)),
        (_MWU_TIED_SIZES, _MWU_TIED_SHIFTS, True, (0.0, 2.0, 3.0)),
    ):
        for n1, n2 in sizes:
            for d in shifts:
                x, y = _mwu_samples(n1, n2, d, tied)
                grid.extend((x, y, m, alt) for m in methods for alt in _TTEST_ALTERNATIVES)
    return grid


def _mwu_twice_ranks(xy: list) -> list[int]:
    """Twice the average ranks (1-based): integers, so everything stays exact."""
    order = sorted(xy)
    first = {}
    count = {}
    for i, v in enumerate(order):
        first.setdefault(v, i + 1)
        count[v] = count.get(v, 0) + 1
    return [2 * first[v] + count[v] - 1 for v in xy]


def _mwu_twice_u1(x: list, y: list) -> int:
    """2 U1 = 2 R1 - n1 (n1 + 1)."""
    n1 = len(x)
    return sum(_mwu_twice_ranks(list(x) + list(y))[:n1]) - n1 * (n1 + 1)


def _mwu_null_counts(n1: int, n2: int) -> list[int]:
    """c[u] = number of the C(n1 + n2, n1) splits with U = u (no ties): the
    coefficients of the Gaussian binomial [n1 + n2, n1]_q, from the recurrence
    c(m, n; u) = c(m - 1, n; u - n) + c(m, n - 1; u) (Mann and Whitney 1947, eq. 2)."""
    # table[m] holds the counts for (m, n) as n grows; start with n = 0: U = 0 only.
    table = [[1] for _ in range(n1 + 1)]
    for n in range(1, n2 + 1):
        new = [[1]]
        for m in range(1, n1 + 1):
            up = table[m]  # (m, n - 1)
            left = new[m - 1]  # (m - 1, n), shifted by n
            c = [0] * (m * n + 1)
            for u, k in enumerate(up):
                c[u] += k
            for u, k in enumerate(left):
                c[u + n] += k
            new.append(c)
        table = new
    return table[n1]


def _mwu_exact_sf(twice_u: int, n1: int, n2: int) -> tuple[int, int]:
    """P(U >= u) under the null hypothesis as (count, total), exactly (no ties, so U
    is a whole number)."""
    if twice_u % 2:
        raise ValueError(f"exact Mann-Whitney p-value at U = {twice_u}/2: U must be whole (ties?)")
    c = _mwu_null_counts(n1, n2)
    return sum(c[twice_u // 2 :]), sum(c)


def _mwu_tie_term(x: list, y: list) -> int:
    counts = {}
    for v in list(x) + list(y):
        counts[v] = counts.get(v, 0) + 1
    return sum(t**3 - t for t in counts.values())


def _mwu_z(twice_u: int, n1: int, n2: int, tie_term: int, continuity: bool) -> mpmath.mpf:
    """(U - n1 n2 / 2 - 0.5) / s with s^2 = n1 n2 / 12 ((n + 1) - sum(t^3 - t) / (n (n - 1))),
    the variance of U with ties (Lehmann 1975, eq. 1.45); without the 0.5 if not continuity.
    Computed as (2 U - n1 n2 - 1) / (2 s) with 4 s^2 = n1 n2 ((n + 1) n (n - 1) - tie_term)
    / (3 n (n - 1)), integers until the square root."""
    n = n1 + n2
    numerator = twice_u - n1 * n2 - (1 if continuity else 0)
    four_var = mpmath.mpf(n1 * n2 * ((n + 1) * n * (n - 1) - tie_term)) / (3 * n * (n - 1))
    return numerator / mpmath.sqrt(four_var)


def _mwu_tested_u(twice_u1: int, n1: int, n2: int, alternative: float) -> tuple[int, int]:
    """2 U for the U the p-value is taken at, and the factor f: U1 (greater), U2
    (less), max(U1, U2) with f = 2 (two-sided), as in SciPy."""
    twice_u2 = 2 * n1 * n2 - twice_u1
    if alternative > 0:
        return twice_u1, 1
    if alternative < 0:
        return twice_u2, 1
    return max(twice_u1, twice_u2), 2


def _mwu_ties(x: list, y: list) -> bool:
    return len(set(x) | set(y)) < len(x) + len(y)


def _mwu_method(x: list, y: list, method: float) -> float:
    """Method 0 resolved by SciPy's and statrs's rule."""
    if method != 0:
        return method
    return 2.0 if (len(x) > 8 and len(y) > 8) or _mwu_ties(x, y) else 1.0


def _mp_mannwhitneyu(x: list, y: list, method: mpmath.mpf, alternative: mpmath.mpf):
    xs, ys = [float(v) for v in x], [float(v) for v in y]  # the inputs are doubles
    n1, n2 = len(xs), len(ys)
    twice_u1 = _mwu_twice_u1(xs, ys)
    twice_u, f = _mwu_tested_u(twice_u1, n1, n2, float(alternative))
    method = _mwu_method(xs, ys, float(method))
    if method == 1:
        count, total = _mwu_exact_sf(twice_u, n1, n2)
        p = min(mpmath.mpf(f * count) / total, mpmath.mpf(1))
    else:
        z = _mwu_z(twice_u, n1, n2, _mwu_tie_term(xs, ys), continuity=method == 2)
        p = min(f * mpmath.erfc(z / mpmath.sqrt(2)) / 2, mpmath.mpf(1))
    return mpmath.mpf(twice_u1) / 2, p


def mannwhitneyu_rounding_bound(x: tuple, y: tuple, method: float, alternative: float) -> float:
    """max(kappa_p, 1) (kappa_U + n) 2^-53 with kappa_U = 0: U is a sum of
    half-integer ranks, exact in double arithmetic, so U and z move only with the
    few rounded operations in s, counted generously by n; kappa_p = |z phi(z) / Q|
    for the asymptotic methods and 1 for the exact one (a ratio of exact counts)."""
    n1, n2 = len(x), len(y)
    method = _mwu_method(x, y, method)
    kappa_p = mpmath.mpf(1)
    if method != 1:
        twice_u, _ = _mwu_tested_u(_mwu_twice_u1(x, y), n1, n2, alternative)
        z = _mwu_z(twice_u, n1, n2, _mwu_tie_term(x, y), continuity=method == 2)
        kappa_p = max(abs(z * mpmath.npdf(z) / (mpmath.erfc(z / mpmath.sqrt(2)) / 2)), 1)
    return float(kappa_p * (n1 + n2) * mpmath.mpf(2) ** -53)


def _sc_mannwhitneyu(
    x: list[float], y: list[float], method: float, alternative: float
) -> tuple[float, float]:
    r = st.mannwhitneyu(
        x,
        y,
        use_continuity=method != 3,
        alternative=_TTEST_ALTERNATIVES[alternative],
        method=_MWU_METHODS[method],
    )
    return float(r.statistic), float(r.pvalue)


MANNWHITNEYU = Spec(
    name="mannwhitneyu",
    description=(
        "Mann-Whitney U test: U1 = R1 - n1 (n1 + 1) / 2 from the average ranks of x in "
        "x and y, and its p-value; method 0 automatic (exact if n1 <= 8 or n2 <= 8 and no "
        "ties, else 2), 1 exact null distribution, 2 normal approximation with the tie "
        "correction and the continuity correction, 3 the same without the continuity "
        "correction; alternative -1 less, 0 two-sided (twice the tail at max(U1, U2), "
        "at most 1), 1 greater"
    ),
    inputs=("x", "y", "method", "alternative"),
    outputs=("statistic", "pvalue"),
    tolerance=1e-13,
    tolerance_reason=(
        "For both outputs, by the rule of ttest_1samp. U1 is a sum of half-integer ranks, "
        "exact in double arithmetic, so its condition number in the data is 0 and only the "
        "few rounded operations in s move z, counted generously as n = n1 + n2; the exact "
        "p-value is a ratio of exact counts (kappa_p = 1), the asymptotic one adds "
        "kappa_p = |z phi(z) / Q| (mannwhitneyu_rounding_bound). The largest bound "
        "max(kappa_p, 1) n 2^-53 on this grid is 8.6e-14 (n1 = 10, n2 = 25, x above y, "
        "without continuity correction: z = 4.6); 1e-13 is the smallest round value above "
        "it (tested). SciPy's worst error is 2.1e-15"
    ),
    grid_description=(
        "x the first n1 and y the next n2 of v_i = (7919 i) mod 1000, x shifted by d: sizes "
        "(n1, n2) in {(3, 6), (6, 3), (4, 5), (5, 4), (8, 8), (8, 20), (20, 8)} with methods "
        "0 to 3, and {(9, 9), (10, 25), (25, 10)} with methods 0, 2 and 3, for d in "
        "{-1000.5, -200.5, 0.5, 150.5, 1000.5} (all values distinct); tied samples with "
        "v_i rounded down to a multiple of 200, sizes {(4, 5), (8, 8), (10, 25)}, d in "
        "{-1000, -200, 0, 200, 1000}, methods 0, 2 and 3; each with alternative -1 (less), "
        "0 (two-sided) and 1 (greater). U1 from 0 to 250 (54 points with a half-integer U1), p-value from "
        "3.2e-7 to 1"
    ),
    grid=_mwu_grid,
    mpmath_fn=_mp_mannwhitneyu,
    scipy_name="scipy.stats.mannwhitneyu",
    scipy_fn=_sc_mannwhitneyu,
)

# --- hypothesis tests: Fisher's exact test -------------------------------------

# 2x2 tables [[a, b], [c, d]] by their margins: row sums n1 = a + b and n2 = c + d,
# first column n = a + c, and a at the ends of its support, next to them, and at
# mode + k sd for k in _FISHER_SDS (sd of the hypergeometric distribution of a).
# Every row and column sum is positive (statrs and SciPy return p = 1 and odds
# ratio NaN otherwise, a convention, not a value), and b c > 0: an odds ratio of
# +inf is a division by zero, not a large finite value, yet the generator would tag
# it overflow, and at an overflow point a finite p-value, even a right one, is
# judged crate wrong.
# Above about 1030 values C(n1 + n2, n) exceeds the largest double, so the
# largest margins test that.
_FISHER_MARGINS = (
    (3, 5, 4),
    (5, 5, 5),
    (10, 10, 8),
    (8, 30, 12),
    (20, 20, 20),
    (50, 40, 30),
    (100, 100, 100),
    (200, 50, 60),
    (400, 400, 400),
    (600, 600, 300),
    (1000, 900, 700),
)
_FISHER_SDS = (-8, -4, -2, -1, -0.5, 0, 0.5, 1, 2, 4, 8)
# Published tables: SciPy's documentation (8, 2, 1, 5) and (6, 2, 1, 4), Fisher's
# tea tasting (3, 1, 1, 3), and the 7 tables of statrs's fisher test cases.
_FISHER_PUBLISHED = (
    (8, 2, 1, 5),
    (6, 2, 1, 4),
    (3, 1, 1, 3),
    (3, 5, 4, 50),
    (61, 118, 2, 1),
    (172, 46, 90, 127),
    (127, 38, 112, 43),
    (186, 177, 111, 154),
    (137, 49, 135, 183),
    (37, 115, 37, 152),
)


def _fisher_support(n1: int, n2: int, n: int) -> tuple[int, int]:
    return max(0, n - n2), min(n, n1)


def _fisher_near_ties(count: int = 12) -> list[tuple[int, int, int, int]]:
    """The first `count` tables (by total, then n1 <= n <= n2) whose probability
    is below another table's by at most 1e-4 relative: the two-sided p-value must
    leave that more probable table out (statrs's tie window is 1e-4 wide)."""
    found = []
    for total in itertools.count(4):
        for n1 in range(1, total // 2 + 1):
            for n in range(n1, total - n1 + 1):
                n2 = total - n1
                lo, hi = _fisher_support(n1, n2, n)
                w = [math.comb(n1, x) * math.comb(n2, n - x) for x in range(lo, hi + 1)]
                s = sorted(set(w))
                for u, v in itertools.pairwise(s):
                    a = lo + w.index(u)
                    table = (a, n1 - a, n - a, n2 - n + a)
                    if (v - u) * 10**4 <= v and table[1] * table[2] > 0:
                        found.append(table)
                        if len(found) == count:
                            return found
    raise AssertionError("unreachable")


def _fisher_tables() -> list[tuple[int, int, int, int]]:
    tables = list(_FISHER_PUBLISHED) + _fisher_near_ties()
    for n1, n2, n in _FISHER_MARGINS:
        lo, hi = _fisher_support(n1, n2, n)
        N = n1 + n2
        mean = n * n1 / N
        sd = math.sqrt(n * n1 * n2 * (N - n) / (N * N * (N - 1)))
        mode = (n + 1) * (n1 + 1) // (N + 2)
        picks = {lo, lo + 1, hi - 1, hi, mode}
        picks |= {round(mean + k * sd) for k in _FISHER_SDS}
        for a in sorted(v for v in picks if lo <= v <= hi):
            table = (a, n1 - a, n - a, n2 - (n - a))
            if table[1] * table[2] > 0 and table not in tables:
                tables.append(table)
    return tables


def _fisher_grid() -> list[tuple[float, float, float, float, float]]:
    return [(*map(float, t), alt) for t in _fisher_tables() for alt in _TTEST_ALTERNATIVES]


def _fisher_weights(a: int, b: int, c: int, d: int) -> tuple[list[int], int, int]:
    """w[x - lo] = C(n1, x) C(n2, n - x) for x in the support of the first cell: the
    number of tables with these margins and first cell x (its hypergeometric
    probability times C(n1 + n2, n)); also lo and the total C(n1 + n2, n)."""
    n1, n2, n = a + b, c + d, a + c
    lo, hi = _fisher_support(n1, n2, n)
    w = [math.comb(n1, x) * math.comb(n2, n - x) for x in range(lo, hi + 1)]
    return w, lo, math.comb(n1 + n2, n)


def _fisher_pvalue_counts(a: int, b: int, c: int, d: int, alternative: float) -> tuple[int, int]:
    """The p-value as (count, total), exactly: P(X <= a) (less), P(X >= a) (greater),
    or the sum of P(x) over every x with P(x) <= P(a) (two-sided), for X the first
    cell under the null hypothesis (hypergeometric, margins fixed)."""
    w, lo, total = _fisher_weights(a, b, c, d)
    i = a - lo
    if alternative < 0:
        return sum(w[: i + 1]), total
    if alternative > 0:
        return sum(w[i:]), total
    return sum(v for v in w if v <= w[i]), total


def _mp_fisher_exact(a, b, c, d, alternative):
    a, b, c, d = (int(v) for v in (a, b, c, d))
    odds = mpmath.mpf(a * d) / (b * c)  # the sample odds ratio; b c > 0 on the grid
    count, total = _fisher_pvalue_counts(a, b, c, d, float(alternative))
    return odds, min(mpmath.mpf(count) / total, mpmath.mpf(1))


def fisher_exact_rounding_bound(
    a: float, b: float, c: float, d: float, alternative: float
) -> float:
    """max(kappa_p, 1) (kappa + n) 2^-53 with kappa = 0 (whole-number inputs) and
    kappa_p = 1 (a ratio of exact counts); n = the number of hypergeometric terms
    in the support, a generous count of the rounded operations of a careful sum
    of the smaller tail. The odds ratio is a d / (b c), within 2 ulp."""
    lo, hi = _fisher_support(int(a + b), int(c + d), int(a + c))
    return float((hi - lo + 1) * mpmath.mpf(2) ** -53)


def _sc_fisher_exact(a: float, b: float, c: float, d: float, alternative: float):
    r = st.fisher_exact(
        [[int(a), int(b)], [int(c), int(d)]], alternative=_TTEST_ALTERNATIVES[alternative]
    )
    return float(r.statistic), float(r.pvalue)


FISHER_EXACT = Spec(
    name="fisher_exact",
    description=(
        "Fisher's exact test on the 2x2 table [[a, b], [c, d]]: the sample odds ratio "
        "a d / (b c) and the p-value from the hypergeometric "
        "distribution of the first cell with all margins fixed; alternative -1 less "
        "(P(X <= a)), 0 two-sided (the sum of P(x) over every x with P(x) <= P(a), "
        "compared exactly, at most 1), 1 greater (P(X >= a))"
    ),
    inputs=("a", "b", "c", "d", "alternative"),
    outputs=("statistic", "pvalue"),
    tolerance=1e-13,
    tolerance_reason=(
        "For both outputs, by the rule of ttest_1samp. The inputs are whole numbers "
        "(condition number 0) and the p-value is a ratio of exact counts (kappa_p = 1), so "
        "only rounding counts: n 2^-53 with n the number of hypergeometric terms in the "
        "support, a generous count for a careful sum of the smaller tail "
        "(fisher_exact_rounding_bound). The largest bound on this grid is 7.8e-14 "
        "(margins 1000, 900, 700: 701 terms); 1e-13 is the smallest round value above it "
        "(tested). The odds ratio is two products and a quotient, exact or within 2 ulp"
    ),
    grid_description=(
        "Published tables (SciPy's documentation, Fisher's tea tasting, statrs's "
        "fisher test cases: 10 tables), the first 12 tables (by total, then n1 <= n <= n2) whose "
        "probability is below another table's by at most 1e-4 relative (the first is "
        "(6, 9, 16, 41)), and tables by their margins (n1 = a + b, n2 = c + d, "
        "n = a + c) in {(3, 5, 4), (5, 5, 5), (10, 10, 8), (8, 30, 12), (20, 20, 20), "
        "(50, 40, 30), (100, 100, 100), (200, 50, 60), (400, 400, 400), (600, 600, 300), "
        "(1000, 900, 700)} with a at both ends of its support, next to them, at the mode, "
        "and at the mean + k sd for k in {+-8, +-4, +-2, +-1, +-0.5, 0}; each with "
        "alternative -1 (less), 0 (two-sided) and 1 (greater). No row or column sum is "
        "zero, and b c > 0 (an infinite odds ratio would be tagged overflow, and a "
        "finite p-value at an overflow point is judged crate wrong), which leaves out a at the top of its support"
    ),
    grid=_fisher_grid,
    mpmath_fn=_mp_fisher_exact,
    scipy_name="scipy.stats.fisher_exact",
    scipy_fn=_sc_fisher_exact,
)

# --- hypothesis tests: one-sample Kolmogorov-Smirnov test ----------------------

# Samples in (0, 1) tested against the uniform distribution on (0, 1), whose cdf
# F(x) = x is exact in statrs and SciPy, so only the statistic and the p-value are
# judged. z_i = ((7919 (i + 1)) mod 2048 + 1/2) / 2048, i = 0..n-1, are distinct
# exact doubles (7919 is odd); x_i = c z_i pushes the sample towards 0 (large D+)
# and x_i = 1 - c (1 - z_i) towards 1 (large D-), both exact for these c; the
# evenly spread x_i = (2 i - 1) / (2 n) give the smallest D.
# method: 0 less (statistic D- = max(F(x_(i)) - (i - 1) / n)), 1 greater
# (D+ = max(i / n - F(x_(i)))), both with the exact one-sided p-value; two-sided with
# D = max(D+, D-) and the p-value 2 exact (Marsaglia, Tsang and Wang 2003),
# 3 asymptotic (Kolmogorov's limit at D sqrt(n)), 4 approximate (twice the
# one-sided p-value, at most 1). statrs refuses the exact method from n = 170; the
# large sample (n = 1100) has the other four methods.
_KS_N = (1, 2, 3, 5, 10, 20, 50, 100, 150)
_KS_LARGE = ((1100, 1.0),)
_KS_SCALES = (1.0, 31 / 32, 7 / 8, 3 / 4, 5 / 8, 1 / 2)
_KS_METHODS = {
    0.0: ("less", "exact"),
    1.0: ("greater", "exact"),
    2.0: ("two-sided", "exact"),
    3.0: ("two-sided", "asymp"),
    4.0: ("two-sided", "approx"),
}


def _ks_sample(n: int, c: float, high: bool) -> tuple[float, ...]:
    z = [((7919 * (i + 1)) % 2048 + 0.5) / 2048 for i in range(n)]
    return tuple(1 - c * (1 - v) if high else c * v for v in z)


def _ks_spread_sample(n: int) -> tuple[float, ...]:
    """x_i = (2 i - 1) / (2 n), i = 1..n: as even as a sample can be, D = 1 / (2 n)
    (the smallest possible, up to the rounding of x_i), so D sqrt(n) is small."""
    return tuple((2 * i - 1) / (2 * n) for i in range(1, n + 1))


def _ks_grid() -> list[tuple[tuple[float, ...], float]]:
    grid = []
    shapes = [(1.0, False)] + [(c, high) for c in _KS_SCALES[1:] for high in (False, True)]
    for n in _KS_N:
        for c, high in shapes:
            x = _ks_sample(n, c, high)
            grid.extend((x, m) for m in _KS_METHODS)
        grid.extend((_ks_spread_sample(n), m) for m in _KS_METHODS)
    for n, c in _KS_LARGE:
        x = _ks_sample(n, c, False)
        grid.extend((x, m) for m in (0.0, 1.0, 3.0, 4.0))
    return grid


def _ks_d(x: list) -> tuple[Fraction, Fraction]:
    """(D+, D-) exactly, from the sorted sample as doubles: D+ = max(i / n - x_(i)),
    D- = max(x_(i) - (i - 1) / n), i = 1..n (F(x) = x)."""
    xs = sorted(Fraction(float(v)) for v in x)
    n = len(xs)
    d_plus = max(Fraction(i + 1, n) - v for i, v in enumerate(xs))
    d_minus = max(v - Fraction(i, n) for i, v in enumerate(xs))
    return d_plus, d_minus


def _ks_statistic(x: list, method: float) -> Fraction:
    d_plus, d_minus = _ks_d(x)
    if method == 0:
        return d_minus
    if method == 1:
        return d_plus
    return max(d_plus, d_minus)


def _mp_frac(q: Fraction) -> mpmath.mpf:
    return mpmath.mpf(q.numerator) / q.denominator


def _smirnov(n: int, d: Fraction) -> Fraction:
    """P(D+ >= d) for a sample of n, exactly (Birnbaum and Tingey 1951, eq. 3):
    d sum_{j=0}^{floor(n (1 - d))} C(n, j) (d + j / n)^(j - 1) (1 - d - j / n)^(n - j);
    0 for d > 1, 1 for d <= 0. With L the common denominator of d and 1 / n, every
    a_j = (d + j / n) L and b_j = (1 - d - j / n) L is a whole number, and the sum is
    (b_0^n + d L sum_{j>=1} C(n, j) a_j^(j - 1) b_j^(n - j)) / L^n (the j = 0 term
    times d is (1 - d)^n). Exact, so a p-value halfway between two doubles rounds
    the same way at every precision."""
    if d <= 0:
        return Fraction(1)
    if d > 1:
        return Fraction(0)
    big_l = d.denominator * n // math.gcd(d.denominator, n)
    dl = d.numerator * (big_l // d.denominator)
    step = big_l // n
    total = (big_l - dl) ** n
    for j in range(1, math.floor(n * (1 - d)) + 1):
        a = dl + j * step
        b = big_l - dl - j * step
        total += dl * math.comb(n, j) * a ** (j - 1) * b ** (n - j)
    return Fraction(total, big_l**n)


def _mp_smirnov(n: int, d: Fraction) -> mpmath.mpf:
    """P(D+ >= d) at the working precision (see _smirnov)."""
    return _mp_frac(_smirnov(n, d))


def _mp_kolmogorov_cdf_mtw(n: int, d: Fraction) -> mpmath.mpf:
    """P(D < d) for a sample of n by Marsaglia, Tsang and Wang (2003, section 2):
    n! / n^n (H^n)_{kk} with k = floor(n d) + 1, h = k - n d and the m x m matrix H,
    m = 2 k - 1. H has no negative entries, so H^n loses nothing; the vector
    H^n e_k is formed by n products."""
    k = math.floor(n * d) + 1
    m = 2 * k - 1
    h = Fraction(k) - n * d
    hm = _mp_frac(h)
    fact = [mpmath.factorial(i) for i in range(m + 1)]
    H = [
        [1 / fact[i - j + 1] if i - j + 1 >= 0 else mpmath.mpf(0) for j in range(m)]
        for i in range(m)
    ]
    for i in range(m):
        H[i][0] -= hm ** (i + 1) / fact[i + 1]
        H[m - 1][i] -= hm ** (m - i) / fact[m - i]
    if 2 * h > 1:
        H[m - 1][0] += _mp_frac(2 * h - 1) ** m / fact[m]
    v = [mpmath.mpf(0)] * m
    v[k - 1] = mpmath.mpf(1)
    for _ in range(n):
        # H[i][j] = 0 for j > i + 1 (lower Hessenberg).
        v = [mpmath.fsum(H[i][j] * v[j] for j in range(min(i + 2, m))) for i in range(m)]
    return v[k - 1] * mpmath.factorial(n) / mpmath.mpf(n) ** n


def _mp_kolmogorov_sf(n: int, d: Fraction) -> mpmath.mpf:
    """P(D >= d) for D = max(D+, D-): 2 P(D+ >= d) for d >= 1/2, where the two
    one-sided events are disjoint (up to a null set); otherwise 1 - P(D < d) with
    the digits that 1 - P loses added first (-log10 of the tail is at most about
    2 n d^2 log10(e) + 2)."""
    if d >= Fraction(1, 2):
        return 2 * _mp_smirnov(n, d)
    if 2 * n * d <= 1:
        return mpmath.mpf(1)  # D >= 1 / (2 n) for every sample
    extra = 20 + math.ceil(0.87 * n * d * d)
    with mpmath.extradps(extra):
        p = 1 - _mp_kolmogorov_cdf_mtw(n, d)
    return +p


def _mp_kolmogorov_limit_sf(t: mpmath.mpf) -> mpmath.mpf:
    """1 - K(t) for Kolmogorov's limit distribution K: 2 sum_{k>=1} (-1)^(k-1)
    e^(-2 k^2 t^2) for t >= 1, else 1 - sqrt(2 pi) / t sum_{k>=1}
    e^(-(2 k - 1)^2 pi^2 / (8 t^2)) (the Jacobi theta form; Feller 1948, eq. 2.6);
    both series converge fast in their range."""
    eps = mpmath.eps
    total = mpmath.mpf(0)
    k = 1
    if t >= 1:
        while True:
            term = mpmath.exp(-2 * k * k * t * t)
            total += term if k % 2 else -term
            if term < eps * total:
                return 2 * total
            k += 1
    while True:
        term = mpmath.exp(-((2 * k - 1) ** 2) * mpmath.pi**2 / (8 * t * t))
        total += term
        if term < eps * total:
            return 1 - mpmath.sqrt(2 * mpmath.pi) / t * total
        k += 1


def _mp_ks_pvalue(n: int, d: Fraction, method: float) -> mpmath.mpf:
    if method in (0, 1):
        return _mp_smirnov(n, d)
    if method == 2:
        return _mp_kolmogorov_sf(n, d)
    if method == 3:
        return _mp_kolmogorov_limit_sf(_mp_frac(d) * mpmath.sqrt(n))
    return min(2 * _mp_smirnov(n, d), mpmath.mpf(1))


def _mp_ks_1samp(x: list, method: mpmath.mpf):
    xs = [float(v) for v in x]  # the inputs are doubles
    d = _ks_statistic(xs, float(method))
    return _mp_frac(d), _mp_ks_pvalue(len(xs), d, float(method))


def ks_1samp_rounding_bound(x: tuple, method: float) -> float:
    """max(kappa_p, 1) (kappa_D + n) 2^-53. D = i / n - x_(i) (or x_(i) - (i - 1) / n)
    has one rounded quotient and one rounded difference, so it is off by up to
    (i / n + D) 2^-53 at its maximising i: kappa_D = (i / n + D) / D. kappa_p =
    |D p'(D) / p|, from a central difference at 40 digits; n counts generously the
    rounded operations of the p-value."""
    xs = sorted(float(v) for v in x)
    n = len(xs)
    d = _ks_statistic(xs, method)
    d_plus = _ks_d(xs)[0]
    if d == d_plus and method != 0:
        frac = max(
            Fraction(i + 1, n) for i, v in enumerate(xs) if Fraction(i + 1, n) - Fraction(v) == d
        )
    else:
        frac = max(Fraction(i, n) for i, v in enumerate(xs) if Fraction(v) - Fraction(i, n) == d)
    kappa_d = _mp_frac((frac + d) / d)
    with mpmath.workdps(40):
        step = d / 10**12
        p = _mp_ks_pvalue(n, d, method)
        p_up = _mp_ks_pvalue(n, d + step, method)
        p_down = _mp_ks_pvalue(n, d - step, method)
        kappa_p = abs((p_up - p_down) / (2 * _mp_frac(step)) * _mp_frac(d) / p) if p else 0
    return float(max(kappa_p, 1) * (kappa_d + n) * mpmath.mpf(2) ** -53)


def _sc_ks_1samp(x: list[float], method: float) -> tuple[float, float]:
    alternative, mode = _KS_METHODS[method]
    r = st.ks_1samp(x, st.uniform.cdf, alternative=alternative, method=mode)
    return float(r.statistic), float(r.pvalue)


KS_1SAMP = Spec(
    name="ks_1samp",
    description=(
        "One-sample Kolmogorov-Smirnov test of x against the uniform distribution on (0, 1) "
        "(F(x) = x): the statistic and its p-value; method 0 less (D- = max(F(x_(i)) - "
        "(i - 1) / n), p = P(D- >= d)), 1 greater (D+ = max(i / n - F(x_(i))), p = P(D+ >= d)), "
        "both exact (Birnbaum and Tingey 1951); two-sided with D = max(D+, D-) and p 2 exact "
        "P(D >= d) (Marsaglia, Tsang and Wang 2003), 3 asymptotic (1 - K(d sqrt(n)), K "
        "Kolmogorov's limit distribution), 4 approximate (min(2 P(D+ >= d), 1))"
    ),
    inputs=("x", "method"),
    outputs=("statistic", "pvalue"),
    tolerance=5e-12,
    tolerance_reason=(
        "For both outputs, by the rule of ttest_1samp. F is exact, and D = i / n - x_(i) (or "
        "x_(i) - (i - 1) / n) has one rounded quotient and one rounded difference, so "
        "kappa_D = (i / n + D) / D at the maximising i; the p-value adds kappa_p = "
        "|D p'(D) / p|, and n counts generously its rounded operations "
        "(ks_1samp_rounding_bound). The largest bound max(kappa_p, 1) (kappa_D + n) 2^-53 "
        "on this grid is 3.3e-12 (n = 150, x pushed towards 0 by c = 1/2, D = 0.53, "
        "p = 2.8e-40 one-sided, kappa_p = 197); 5e-12 is the smallest round value above it "
        "(tested). SciPy is wrong at 4 two-sided exact points at n = 150 (up to 2.6e-6: it "
        "switches to an approximation above n = 140); its worst below that is 3.6e-12"
    ),
    grid_description=(
        "z_i = ((7919 (i + 1)) mod 2048 + 1/2) / 2048, i = 0..n-1 (distinct exact doubles), "
        "and x = z, x = c z or x = 1 - c (1 - z) for c in {31/32, 7/8, 3/4, 5/8, 1/2} "
        "and the evenly spread x_i = (2 i - 1) / (2 n) (12 samples per n), for n in {1, 2, 3, "
        "5, 10, 20, 50, 100, 150} with methods 0 to 4, and x = z for n = 1100 with methods 0, "
        "1, 3 and 4 (statrs's exact method stops at n = 169). D from 3.7e-4 to 0.93, p-value "
        "from 2.8e-40 to 1"
    ),
    grid=_ks_grid,
    mpmath_fn=_mp_ks_1samp,
    scipy_name="scipy.stats.ks_1samp",
    scipy_fn=_sc_ks_1samp,
)

# --- hypothesis tests: two-sample Kolmogorov-Smirnov test ----------------------

# Two samples x (size n1) and y (size n2), compared through their empirical cdfs F1
# and F2: D+ = max(F1 - F2), D- = max(F2 - F1) (both at least 0, as the cdfs agree
# below every value), D = max(D+, D-). With m >= n the larger and smaller size:
# method 0 less (D-) and 1 greater (D+), each with Hodges's (1957, eq. 5.3)
# approximation exp(-2 z^2 - 2 z (m + 2 n) / (3 sqrt(m n (m + n)))), z = d sqrt(m n /
# (m + n)), as statrs and SciPy write it; 2 two-sided exact P(D >= d) when no value
# repeats; 3 two-sided asymptotic 1 - K(d sqrt(m n / (m + n))), K Kolmogorov's limit
# distribution. The untied samples are _mwu_samples with half-integer shifts and an
# interleaved pair (x_i = 2 n2 i, y_j = 2 n1 j - 1: F1 and F2 alternate, so D is
# small); statrs refuses the exact method for n1 n2 > 10000, so (101, 100) has
# methods 0, 1 and 3 only. The tied samples (values repeat within and across the
# samples) have methods 0, 1 and 3: the exact null distribution with ties is not the
# one statrs and SciPy compute. Among them y is x repeated k times, so F1 = F2
# everywhere and D = 0.
_KS2_SIZES = ((1, 1), (1, 8), (8, 1), (3, 6), (6, 3), (4, 5), (8, 8), (8, 20), (20, 8),
              (10, 25), (50, 50), (100, 100))  # fmt: skip
_KS2_LARGE_SIZES = ((101, 100),)
_KS2_TIED_SIZES = ((4, 5), (8, 8), (10, 25))
_KS2_REPEATS = ((3, 1), (3, 2), (10, 1), (10, 3))
_KS2_METHODS = {
    0.0: ("less", "asymp"),
    1.0: ("greater", "asymp"),
    2.0: ("two-sided", "exact"),
    3.0: ("two-sided", "asymp"),
}


def _ks2_interleaved(n1: int, n2: int) -> tuple[tuple[float, ...], tuple[float, ...]]:
    return (
        tuple(float(2 * n2 * i) for i in range(1, n1 + 1)),
        tuple(float(2 * n1 * j - 1) for j in range(1, n2 + 1)),
    )


def _ks2_grid() -> list[tuple[tuple[float, ...], tuple[float, ...], float]]:
    grid = []
    for sizes, methods in ((_KS2_SIZES, (0.0, 1.0, 2.0, 3.0)), (_KS2_LARGE_SIZES, (0.0, 1.0, 3.0))):
        for n1, n2 in sizes:
            pairs = [_mwu_samples(n1, n2, d, False) for d in _MWU_SHIFTS]
            pairs.append(_ks2_interleaved(n1, n2))
            grid.extend((x, y, m) for x, y in pairs for m in methods)
    tied = [_mwu_samples(n1, n2, d, True) for n1, n2 in _KS2_TIED_SIZES for d in _MWU_TIED_SHIFTS]
    for n, k in _KS2_REPEATS:
        x = _mwu_samples(n, 0, 0.0, True)[0]
        tied.append((x, x * k))
    grid.extend((x, y, m) for x, y in tied for m in (0.0, 1.0, 3.0))
    return grid


def _ks2_d(x: list, y: list) -> tuple[Fraction, Fraction]:
    """(D+, D-) exactly: F1 - F2 and F2 - F1 at every value of either sample (the
    empirical cdfs only change there), and 0."""
    n1, n2 = len(x), len(y)
    diffs = [
        Fraction(sum(u <= t for u in x), n1) - Fraction(sum(u <= t for u in y), n2)
        for t in set(x) | set(y)
    ]
    return max([Fraction(0), *diffs]), max([Fraction(0)] + [-v for v in diffs])


def _ks2_statistic(x: list, y: list, method: float) -> Fraction:
    d_plus, d_minus = _ks2_d(x, y)
    if method == 0:
        return d_minus
    if method == 1:
        return d_plus
    return max(d_plus, d_minus)


def _ks2_exact_sf(n1: int, n2: int, d: Fraction) -> Fraction:
    """P(D >= d) exactly when no value repeats: under the null hypothesis every one of
    the C(n1 + n2, n1) orders of the pooled sample is equally likely, and an order is
    a lattice path from (0, 0) to (n1, n2), one step in i for each x and in j for each
    y; D < d exactly when |i / n1 - j / n2| < d at every point of the path. The paths
    that stay inside are counted in exact integers (|i n2 - j n1| < d n1 n2)."""
    bound = d * n1 * n2
    row = [1] + [0] * n2
    for j in range(1, n2 + 1):
        row[j] = row[j - 1] if abs(j * n1) < bound else 0
    for i in range(1, n1 + 1):
        row[0] = row[0] if abs(i * n2) < bound else 0
        for j in range(1, n2 + 1):
            row[j] = row[j] + row[j - 1] if abs(i * n2 - j * n1) < bound else 0
    return 1 - Fraction(row[n2], math.comb(n1 + n2, n1))


def _mp_hodges(d: Fraction, n1: int, n2: int) -> mpmath.mpf:
    """Hodges's eq. 5.3 with m the larger and n the smaller size."""
    m, n = max(n1, n2), min(n1, n2)
    z = _mp_frac(d) * mpmath.sqrt(mpmath.mpf(m * n) / (m + n))
    return mpmath.exp(-2 * z * z - 2 * z * (m + 2 * n) / (3 * mpmath.sqrt(m * n * (m + n))))


def _mp_ks2_pvalue(n1: int, n2: int, d: Fraction, method: float) -> mpmath.mpf:
    if method in (0, 1):
        return _mp_hodges(d, n1, n2)
    if method == 2:
        return _mp_frac(_ks2_exact_sf(n1, n2, d))
    if d == 0:
        return mpmath.mpf(1)  # 1 - K(0); the theta form divides by t
    t = _mp_frac(d) * mpmath.sqrt(mpmath.mpf(n1 * n2) / (n1 + n2))
    return _mp_kolmogorov_limit_sf(t)


def _mp_ks_2samp(x: list, y: list, method: mpmath.mpf):
    xs, ys = [float(v) for v in x], [float(v) for v in y]  # the inputs are doubles
    d = _ks2_statistic(xs, ys, float(method))
    return _mp_frac(d), _mp_ks2_pvalue(len(xs), len(ys), d, float(method))


def ks_2samp_rounding_bound(x: tuple, y: tuple, method: float) -> float:
    """max(kappa_p, 1) (kappa_D + n) 2^-53 with n = n1 + n2. A careful method forms
    D = i / n1 - j / n2 with two rounded quotients and a rounded difference, so it is
    off by up to (i / n1 + j / n2 + D) 2^-53 at the maximising (i, j): kappa_D =
    (F1 + F2 + D) / D there, and 0 for D = 0 (equal quotients round alike). kappa_p:
    1 for the exact method (it depends on d only through the whole number d n1 n2);
    |d p'(d) / p| otherwise, from a central difference at 40 digits."""
    xs, ys = [float(v) for v in x], [float(v) for v in y]
    n1, n2 = len(xs), len(ys)
    d = _ks2_statistic(xs, ys, method)
    if d == 0:
        kappa_d = mpmath.mpf(0)
    else:
        f_sum = max(
            Fraction(sum(u <= t for u in xs), n1) + Fraction(sum(u <= t for u in ys), n2)
            for t in set(xs) | set(ys)
            if abs(Fraction(sum(u <= t for u in xs), n1) - Fraction(sum(u <= t for u in ys), n2))
            == d
        )
        kappa_d = _mp_frac((f_sum + d) / d)
    kappa_p = mpmath.mpf(1)
    if method != 2 and d != 0:
        with mpmath.workdps(40):
            step = d / 10**12
            p = _mp_ks2_pvalue(n1, n2, d, method)
            p_up = _mp_ks2_pvalue(n1, n2, d + step, method)
            p_down = _mp_ks2_pvalue(n1, n2, d - step, method)
            kappa_p = abs((p_up - p_down) / (2 * _mp_frac(step)) * _mp_frac(d) / p)
    return float(max(kappa_p, 1) * (kappa_d + n1 + n2) * mpmath.mpf(2) ** -53)


def _sc_ks_2samp(x: list[float], y: list[float], method: float) -> tuple[float, float]:
    alternative, mode = _KS2_METHODS[method]
    r = st.ks_2samp(x, y, alternative=alternative, method=mode)
    if method != 3:
        return float(r.statistic), float(r.pvalue)
    # SciPy's two-sided asymptotic p-value is the exact one-sample distribution at
    # round(m n / (m + n)), not Kolmogorov's limit; its limit is kstwobign.
    en = len(x) * len(y) / (len(x) + len(y))
    return float(r.statistic), float(st.kstwobign.sf(r.statistic * math.sqrt(en)))


KS_2SAMP = Spec(
    name="ks_2samp",
    description=(
        "Two-sample Kolmogorov-Smirnov test of x (size n1) against y (size n2), with "
        "empirical cdfs F1 and F2 and m >= n the larger and smaller size: the statistic and "
        "its p-value; method 0 less (D- = max(F2 - F1)) and 1 greater (D+ = max(F1 - F2)), "
        "both with Hodges's approximation p = exp(-2 z^2 - 2 z (m + 2 n) / (3 sqrt(m n "
        "(m + n)))), z = d sqrt(m n / (m + n)) (Hodges 1957, eq. 5.3); two-sided with "
        "D = max(D+, D-) and p 2 exact P(D >= d) without ties, 3 asymptotic 1 - K(d sqrt(m n "
        "/ (m + n))), K Kolmogorov's limit distribution"
    ),
    inputs=("x", "y", "method"),
    outputs=("statistic", "pvalue"),
    tolerance=5e-12,
    tolerance_reason=(
        "For both outputs, by the rule of ttest_1samp. A careful method forms D = i / n1 - "
        "j / n2 with two rounded quotients and a rounded difference, so kappa_D = (F1 + F2 + "
        "D) / D at the maximising value (0 for D = 0, where equal quotients round alike); the "
        "exact p-value depends on d only through the whole number d n1 n2 (kappa_p = 1), the "
        "asymptotic ones add kappa_p = |d p'(d) / p|; n = n1 + n2 counts generously the rounded "
        "operations (ks_2samp_rounding_bound). The largest bound max(kappa_p, 1) (kappa_D + n) "
        "2^-53 on this grid is 4.6e-12 (n1 = 101, n2 = 100, the samples apart, D = 1, Hodges's "
        "p = 8.3e-45, kappa_p = 202); 5e-12 is the smallest round value above it (tested). "
        "SciPy returns 1.1e-16 instead of D = 0 at 3 tied points; its worst error elsewhere is "
        "1.4e-14"
    ),
    grid_description=(
        "x the first n1 and y the next n2 of v_i = (7919 i) mod 1000, x shifted by d in "
        "{-1000.5, -200.5, 0.5, 150.5, 1000.5} (all values distinct), and the interleaved "
        "x_i = 2 n2 i, y_j = 2 n1 j - 1: sizes (n1, n2) in {(1, 1), (1, 8), (8, 1), (3, 6), "
        "(6, 3), (4, 5), (8, 8), (8, 20), (20, 8), (10, 25), (50, 50), (100, 100)} with methods "
        "0 to 3, and (101, 100) with methods 0, 1 and 3 (statrs's exact method stops at "
        "n1 n2 = 10000); tied samples (v_i rounded down to a multiple of 200, shifts in "
        "{-1000, -200, 0, 200, 1000}, sizes (4, 5), (8, 8), (10, 25)) and y = x repeated k "
        "times for (n1, k) in {(3, 1), (3, 2), (10, 1), (10, 3)} (D = 0), with methods 0, 1 and "
        "3. D from 0 (73 points) to 1, p-value from 2.2e-59 to 1"
    ),
    grid=_ks2_grid,
    mpmath_fn=_mp_ks_2samp,
    scipy_name="scipy.stats.ks_2samp (method 3: scipy.stats.kstwobign.sf)",
    scipy_fn=_sc_ks_2samp,
)

# --- hypothesis tests: Anderson-Darling test -----------------------------------

# The statistic of a sample x_(1) <= ... <= x_(n) against a fully specified cdf F with
# tail S = 1 - F (Anderson and Darling 1954; D'Agostino and Stephens 1986, eq. 4.2):
# A^2 = -n - (1 / n) sum_{i=1}^n (2 i - 1) (log F(x_(i)) + log S(x_(n+1-i))).
# The p-value is the published approximation statrs uses (D'Agostino and Stephens
# 1986, Table 4.9, for a normal sample with estimated mean and variance): with
# z = A^2 (1 + 0.75 / n + 2.25 / n^2), p = exp(1.2937 - 5.709 z + 0.0186 z^2) for
# z >= 0.6, exp(0.9177 - 4.279 z - 1.38 z^2) for 0.34 <= z < 0.6, 1 - exp(-8.318 +
# 42.796 z - 59.938 z^2) for 0.2 <= z < 0.34, else 1 - exp(-13.436 + 101.14 z -
# 223.73 z^2). It is an empirical fit, so it is checked only as that formula, at the
# true A^2; it is smallest at z = 153.47 and rises again after, exceeding 1 above
# z = 306.71. dist 0 is the uniform distribution
# on (0, 1) (F(x) = x, which statrs computes exactly), 1 the exponential with rate 1
# (F = 1 - e^-x, S = e^-x) at x >= 1/2, where statrs's cdf has no cancellation
# (finding 023 is at small x).
_AD_N = (1, 2, 3, 5, 10, 20, 50, 100)
_AD_SCALES = (1.0, 7 / 8, 1 / 2, 1 / 8)
_AD_TINY = ((1, 2.0**-120), (2, 2.0**-100), (5, 2.0**-40), (5, 2.0**-20))
_AD_EXP_N = (5, 20, 100)
_AD_EXP_WIDTHS = (1.0, 3.0)
_AD_EXP_FAR = (10.0, 20.0, 30.0, 36.0, 38.0, 40.0, 100.0, 745.0, 800.0)
_AD_BRANCHES = (("0.6", "1.2937", "-5.709", "0.0186", False),
                ("0.34", "0.9177", "-4.279", "-1.38", False),
                ("0.2", "-8.318", "42.796", "-59.938", True),
                ("0", "-13.436", "101.14", "-223.73", True))  # fmt: skip


def _ad_grid() -> list[tuple[tuple[float, ...], float]]:
    grid = []
    for n in _AD_N:
        for c in _AD_SCALES:
            for high in (False, True) if c != 1 else (False,):
                grid.append((_ks_sample(n, c, high), 0.0))
        grid.append((_ks_spread_sample(n), 0.0))
    grid.extend((_ks_sample(n, c, False), 0.0) for n, c in _AD_TINY)
    for n in _AD_EXP_N:
        for w in _AD_EXP_WIDTHS:
            x = tuple(0.5 + w * v for v in _ks_sample(n, 1.0, False))
            grid.append((x, 1.0))
            # The largest value moved far into the upper tail.
            top = x.index(max(x))
            grid.extend((x[:top] + (far,) + x[top + 1 :], 1.0) for far in _AD_EXP_FAR)
    return grid


def _mp_ad_logs(v: mpmath.mpf, dist: float) -> tuple[mpmath.mpf, mpmath.mpf]:
    """(log F(v), log S(v))."""
    if dist == 0:
        return mpmath.log(v), mpmath.log(1 - v)
    return mpmath.log(-mpmath.expm1(-v)), -v


def _mp_ad_statistic(x: list, dist: float) -> mpmath.mpf:
    xs = sorted(mpmath.mpf(float(v)) for v in x)  # the inputs are doubles
    n = len(xs)
    logs = [_mp_ad_logs(v, dist) for v in xs]
    total = mpmath.fsum((2 * i + 1) * (logs[i][0] + logs[n - 1 - i][1]) for i in range(n))
    return -n - total / n


def _ad_z(a2: mpmath.mpf, n: int) -> mpmath.mpf:
    return a2 * (1 + mpmath.mpf(3) / (4 * n) + mpmath.mpf(9) / (4 * n * n))


def _ad_branch(z: mpmath.mpf):
    return next(b for b in _AD_BRANCHES if z >= mpmath.mpf(b[0]))


def _mp_ad_pvalue(z: mpmath.mpf) -> mpmath.mpf:
    _, c0, c1, c2, complement = _ad_branch(z)
    q = mpmath.mpf(c0) + mpmath.mpf(c1) * z + mpmath.mpf(c2) * z * z
    return 1 - mpmath.exp(q) if complement else mpmath.exp(q)


def _mp_anderson(x: list, dist: mpmath.mpf):
    xs = [float(v) for v in x]
    a2 = _mp_ad_statistic(xs, float(dist))
    return a2, _mp_ad_pvalue(_ad_z(a2, len(xs)))


def anderson_rounding_bound(x: tuple, dist: float) -> float:
    """max(kappa_p, 1) (kappa_A + n) 2^-53. A careful method rounds F and S (each off
    by 2^-53 relative, so each log by 2^-53 absolute) and each log (2^-53 relative):
    kappa_A = (1 / n) sum (2 i - 1) (2 + |log F_(i)| + |log S_(n+1-i)|) / A^2, the
    first part being 2 n. kappa_p = |z p'(z) / p| of the branch at z; n counts
    generously the other rounded operations. The sum of the n terms is assumed
    accurate (compensated or exact summation): where A^2 = -n - beta cancels, plain
    summation in some orders loses more than this bound."""
    xs = sorted(float(v) for v in x)
    n = len(xs)
    with mpmath.workdps(40):
        logs = [_mp_ad_logs(mpmath.mpf(v), dist) for v in xs]
        weighted = mpmath.fsum(
            (2 * i + 1) * (abs(logs[i][0]) + abs(logs[n - 1 - i][1])) for i in range(n)
        )
        a2 = _mp_ad_statistic(xs, dist)
        kappa_a = (2 * n + weighted / n) / a2
        z = _ad_z(a2, n)
        _, c0, c1, c2, complement = _ad_branch(z)
        q = mpmath.mpf(c0) + mpmath.mpf(c1) * z + mpmath.mpf(c2) * z * z
        dq = mpmath.mpf(c1) + 2 * mpmath.mpf(c2) * z
        p = _mp_ad_pvalue(z)
        kappa_p = abs(z * dq * (mpmath.exp(q) if complement else p) / p)
        return float(max(kappa_p, 1) * (kappa_a + n) * mpmath.mpf(2) ** -53)


def _sc_anderson(x: list[float], dist: float) -> tuple[float, float]:
    # SciPy's statistic for a fully specified distribution (from logcdf and logsf);
    # its Monte Carlo p-value is not used: SciPy has no counterpart of the published
    # formula, so the formula is evaluated in doubles on SciPy's statistic.
    r = st.goodness_of_fit(
        st.uniform if dist == 0 else st.expon,
        x,
        known_params={"loc": 0.0, "scale": 1.0},
        statistic="ad",
        n_mc_samples=1,
        rng=np.random.default_rng(0),
    )
    a2 = float(r.statistic)
    z = a2 * (1 + 0.75 / len(x) + 2.25 / len(x) ** 2)
    _, c0, c1, c2, complement = next(b for b in _AD_BRANCHES if z >= float(b[0]))
    q = float(c0) + float(c1) * z + float(c2) * z * z
    return a2, float(1 - np.exp(q) if complement else np.exp(q))


ANDERSON = Spec(
    name="anderson",
    description=(
        "Anderson-Darling test of x against a fully specified distribution (dist 0 uniform "
        "on (0, 1), 1 exponential with rate 1): the statistic A^2 = -n - (1 / n) sum (2 i - 1) "
        "(log F(x_(i)) + log(1 - F(x_(n+1-i)))) and the p-value of D'Agostino and Stephens's "
        "approximation (1986, Table 4.9) at z = A^2 (1 + 0.75 / n + 2.25 / n^2): exp(1.2937 - "
        "5.709 z + 0.0186 z^2) for z >= 0.6, exp(0.9177 - 4.279 z - 1.38 z^2) for z >= 0.34, "
        "1 - exp(-8.318 + 42.796 z - 59.938 z^2) for z >= 0.2, else 1 - exp(-13.436 + "
        "101.14 z - 223.73 z^2), evaluated exactly as written (an empirical fit for normal "
        "samples with estimated parameters; smallest at z = 153.47, it rises after that and "
        "exceeds 1 above z = 306.71)"
    ),
    inputs=("x", "dist"),
    outputs=("statistic", "pvalue"),
    tolerance=3e-12,
    tolerance_reason=(
        "For both outputs, by the rule of ttest_1samp. A careful method rounds F and S = 1 - F "
        "(computed as the tail, not as 1 - F) and their logarithms, so A^2 is off by up to "
        "about kappa_A 2^-53, kappa_A = (2 n + (1 / n) sum (2 i - 1) (|log F_(i)| + "
        "|log S_(n+1-i)|)) / A^2; the p-value adds kappa_p = |z p'(z) / p| of its branch, and n "
        "counts generously the other rounded operations (anderson_rounding_bound). The sum "
        "of the n terms is taken as accurate (compensated summation costs little): at the "
        "point below, where -n - beta cancels about 8700-fold, plain summation is 1.4e-12 "
        "off in statrs's order and up to 7.6e-12 in other orders, so a method that sums "
        "plainly is not careful by this rule. The largest bound "
        "max(kappa_p, 1) (kappa_A + n) 2^-53 on this grid is 2.9e-12 (the evenly spread "
        "uniform sample of 100 values, A^2 = 0.0115, the smallest on the grid); 3e-12 is the "
        "smallest round value above it (tested). No grid point has z within 0.024 of a branch "
        "boundary (tested), so rounding cannot change the branch. SciPy's statistic (and the "
        "formula in doubles on it) is within 2.1e-13 everywhere"
    ),
    grid_description=(
        "dist 0: z_i = ((7919 (i + 1)) mod 2048 + 1/2) / 2048, i = 0..n-1, as x = z, x = c z "
        "or x = 1 - c (1 - z) for c in {7/8, 1/2, 1/8}, and the evenly spread x_i = (2 i - 1) "
        "/ (2 n), for n in {1, 2, 3, 5, 10, 20, 50, 100}; x = c z for (n, c) in {(1, 2^-120), "
        "(2, 2^-100), (5, 2^-40), (5, 2^-20)} (far from uniform: A^2 from 66 to 137). dist 1: "
        "x = 1/2 + w z for n in {5, 20, 100} and w in {1, 3}, and the same with the largest "
        "value replaced by 10, 20, 30, 36, 38, 40, 100, 745 or 800 (far in the upper tail). "
        "A^2 from 0.0115 to 167, z from 0.0116 to 329, p-value from 4.4e-190 to 1.0e60 (9 "
        "points with z above 153.47, where the formula rises again; one, z = 329, above 1)"
    ),
    grid=_ad_grid,
    mpmath_fn=_mp_anderson,
    scipy_name=(
        "scipy.stats.goodness_of_fit(statistic='ad', known parameters).statistic; "
        "p-value: the formula in doubles on SciPy's statistic"
    ),
    scipy_fn=_sc_anderson,
)


# --- correlation tests: Pearson, Spearman, Kendall ------------------------------

# Paired samples from two fixed scrambled patterns (no randomness): u_i, the
# t-test pattern, and w_i = ((5601 i + 17) mod 997 - 498) / 1000.
# x_i = loc + u_i and y_i = sign x_i + c w_i, so c sets how far the correlation
# is from +-1.
_CORR_N = (3, 4, 5, 10, 30)
_PEARSON_SHAPES = (
    (0.0, 1.0, (0.01, 0.3, 1.0, 3.0, 30.0)),
    (10.0, -1.0, (0.3, 1.0, 3.0, 30.0)),
)  # loc, sign, c
_PEARSON_SCALES = (1e-9, 1e-160, 1e-200, 1e100, 1e200)
# Whole numbers with whole means: the sums of every method are exact.
_PEARSON_PERFECT = (
    ((1.0, 2.0, 3.0), (2.0, 4.0, 6.0)),
    ((1.0, 2.0, 3.0), (3.0, 2.0, 1.0)),
    ((1.0, 2.0, 3.0, 4.0, 5.0), (2.0, 4.0, 6.0, 8.0, 10.0)),
    ((1.0, 2.0, 3.0, 4.0, 5.0), (9.0, 6.0, 3.0, 0.0, -3.0)),
)
_PEARSON_ZERO = ((-2.0, -1.0, 0.0, 1.0, 2.0), (4.0, 1.0, 0.0, 1.0, 4.0))
# One constant sample or both: the coefficient is 0 / 0. The rounded mean of
# three times 0.1 is not 0.1, so its deviations do not vanish in doubles.
_CORR_CONSTANT = (
    ((2.0, 2.0, 2.0, 2.0, 2.0), (1.0, 3.0, 2.0, 5.0, 4.0)),
    ((1.0, 3.0, 2.0, 5.0, 4.0), (2.0, 2.0, 2.0, 2.0, 2.0)),
    ((2.0, 2.0, 2.0, 2.0, 2.0), (5.0, 5.0, 5.0, 5.0, 5.0)),
    ((0.1, 0.1, 0.1), (1.0, 2.0, 4.0)),
)
_PEARSON_NEAR_D = (1e-6, 1e-7, 1e-8)


def _corr_sample(n: int, loc: float, sign: float, c: float) -> tuple[tuple, tuple]:
    x = _ttest_sample(n, loc)
    w = [((5601 * i + 17) % 997 - 498) / 1000 for i in range(n)]
    return x, tuple(sign * a + c * b for a, b in zip(x, w, strict=True))


def _corr_tags(x: tuple, y: tuple, *_: float) -> list[str]:
    # A constant sample has no spread: the coefficient is 0 / 0.
    return [POLE] if len(set(x)) == 1 or len(set(y)) == 1 else []


def _pearsonr_grid() -> list[tuple[tuple[float, ...], tuple[float, ...], float]]:
    pairs = [
        _corr_sample(n, loc, sign, c)
        for n in _CORR_N
        for loc, sign, cs in _PEARSON_SHAPES
        for c in cs
    ]
    pairs += [*_PEARSON_PERFECT, _PEARSON_ZERO]
    points = [(x, y, alt) for x, y in pairs for alt in _TTEST_ALTERNATIVES]
    for c in (1.0, 3.0):
        points.append((*_corr_sample(100, 0.0, 1.0, c), 0.0))
    x, y = _corr_sample(5, 0.0, 1.0, 1.0)
    for s in _PEARSON_SCALES:
        points.append((tuple(s * v for v in x), tuple(s * v for v in y), 0.0))
    points.extend((x, y, 0.0) for x, y in _CORR_CONSTANT)
    return points


def _corr_sums(x: list, y: list) -> tuple[Fraction, Fraction, Fraction]:
    """n times (Sxx, Syy, Sxy), the sums of squared deviations and of their
    products, exactly: n sum(x y) - sum(x) sum(y) on the double inputs."""
    xs, ys = [Fraction(float(v)) for v in x], [Fraction(float(v)) for v in y]
    n, sx, sy = len(xs), sum(xs), sum(ys)
    return (
        n * sum(v * v for v in xs) - sx * sx,
        n * sum(v * v for v in ys) - sy * sy,
        n * sum(a * b for a, b in zip(xs, ys, strict=True)) - sx * sy,
    )


def _mp_fraction(q: Fraction) -> mpmath.mpf:
    return mpmath.mpf(q.numerator) / q.denominator


def _mp_corr_test(sums: tuple[Fraction, Fraction, Fraction], n: int, alternative: float):
    """(r, p-value) from the exact sums: r = Sxy / sqrt(Sxx Syy) and Student's t with
    n - 2 degrees of freedom at t = r sqrt((n - 2) / (1 - r^2)) (Fisher 1915; exact
    for bivariate normal data). 1 - r^2 is exact, so nothing cancels near |r| = 1;
    at |r| = 1 t is infinite."""
    sxx, syy, sxy = sums
    sign = (sxy > 0) - (sxy < 0)
    r2 = Fraction(sxy * sxy) / (sxx * syy)
    r = sign * mpmath.sqrt(_mp_fraction(r2))
    if r2 == 1:
        return r, mpmath.mpf(1 if alternative * sign < 0 else 0)
    t = sign * mpmath.sqrt(_mp_fraction((n - 2) * r2 / (1 - r2)))
    df = mpmath.mpf(n - 2)
    if alternative == 0:
        return r, 2 * _mp_t_sf(df, abs(t))
    return r, _mp_t_sf(df, t if alternative > 0 else -t)


def _mp_pearsonr(x: list[mpmath.mpf], y: list[mpmath.mpf], alternative: mpmath.mpf):
    return _mp_corr_test(_corr_sums(x, y), len(x), float(alternative))


def _corr_t_condition(r: mpmath.mpf, r2: Fraction, n: int, alternative: float) -> mpmath.mpf:
    """|t f(t) / P|, the p-value's relative condition number in t (0 < r^2 < 1)."""
    df = mpmath.mpf(n - 2)
    t = r * mpmath.sqrt(df / _mp_fraction(1 - r2))
    if alternative == 0:
        return abs(t) * _mp_t_pdf(df, t) / _mp_t_sf(df, abs(t))
    return abs(t) * _mp_t_pdf(df, t) / _mp_t_sf(df, t if alternative > 0 else -t)


def pearsonr_rounding_bounds(x: tuple, y: tuple, alternative: float) -> tuple[float, float]:
    """((kappa_r + n) 2^-53, max(kappa_p, 1) (kappa_t + n) 2^-53): what a careful
    double-precision method may lose in r and in the p-value.

    kappa_r = (sum |x_i dr/dx_i| + sum |y_i dr/dy_i|) / |r| with
    dr/dy_i = (dx_i - (Sxy / Syy) dy_i) / sqrt(Sxx Syy) (dx, dy the deviations from
    the means; dr/dx_i likewise), and t = r sqrt((n - 2) / (1 - r^2)) has
    kappa_t = kappa_r / (1 - r^2). Near |r| = 1 the derivatives are residuals and
    shrink with sqrt(1 - r^2), so kappa_t grows only like 1 / sqrt(1 - r^2): a
    method that forms 1 - r^2 from the residuals reaches the bound, one that
    subtracts r^2 from 1 loses 2^-53 / (1 - r^2). Both are 0 where r is exactly 0
    or +-1 (whole numbers, where every operation is exact; tested)."""
    n = len(x)
    sxx, syy, sxy = _corr_sums(x, y)
    r2 = Fraction(sxy * sxy) / (sxx * syy)
    if r2 in (0, 1):
        return 0.0, 0.0
    xs, ys = [Fraction(v) for v in x], [Fraction(v) for v in y]
    mx, my = sum(xs) / n, sum(ys) / n
    moved = sum(
        abs(a * (b - my - sxy / sxx * (a - mx))) + abs(b * (a - mx - sxy / syy * (b - my)))
        for a, b in zip(xs, ys, strict=True)
    )
    r = mpmath.sqrt(_mp_fraction(r2)) * (1 if sxy > 0 else -1)
    kappa_r = _mp_fraction(moved) * n / mpmath.sqrt(_mp_fraction(sxx * syy)) / abs(r)
    kappa_t = kappa_r / _mp_fraction(1 - r2)
    kappa_p = _corr_t_condition(r, r2, n, alternative)
    u = mpmath.mpf(2) ** -53
    return float((kappa_r + n) * u), float(max(kappa_p, 1) * (kappa_t + n) * u)


def _sc_pearsonr(x: list[float], y: list[float], alternative: float) -> tuple[float, float]:
    r = st.pearsonr(x, y, alternative=_TTEST_ALTERNATIVES[alternative])
    return float(r.statistic), float(r.pvalue)


_CORR_DESCRIPTION = (
    "x_i = loc + u_i, y_i = sign x_i + c w_i with u_i = ((7919 i) mod 1000 - 500) / 1000 and "
    "w_i = ((5601 i + 17) mod 997 - 498) / 1000, i = 0..n-1"
)

PEARSONR = Spec(
    name="pearsonr",
    description=(
        "Pearson's correlation coefficient r = Sxy / sqrt(Sxx Syy) of two samples and its "
        "p-value from Student's t with n - 2 degrees of freedom at t = r sqrt((n - 2) / "
        "(1 - r^2)); alternative -1 less, 0 two-sided, 1 greater"
    ),
    inputs=("x", "y", "alternative"),
    outputs=("statistic", "pvalue"),
    tolerance=1e-12,
    tolerance_reason=(
        "For both outputs, by the rule of ttest_1samp. The inputs are exact, but r and t are "
        "formed from sums of n rounded terms, so a careful method is off by up to about "
        "(kappa_r + n) 2^-53 in r and max(kappa_p, 1) (kappa_t + n) 2^-53 in the p-value: "
        "kappa_r and kappa_t = kappa_r / (1 - r^2) are the relative condition numbers of r and "
        "t in the data and kappa_p = |t f(t) / P| (pearsonr_rounding_bounds). The largest on "
        "this grid are 9.3e-14 for r and 7.0e-13 for the p-value (n = 30, loc = 10, c = 0.3); 1e-12 is the smallest round "
        "value above both (tested, also with a plain double evaluation that forms 1 - r^2 from "
        "the residuals). Forming 1 - r^2 from the rounded r loses 2^-53 / (1 - r^2) instead, "
        "which a careful method avoids and the bound does not allow. Where r is exactly 0 or "
        "+-1 every sum is exact in double arithmetic. SciPy is off at 16 points: the p-value for "
        "c = 0.01 (up to 7.2e-11) and r = +-1 at n = 3, where its r is 1 - 2.2e-16 and its p-value "
        "1.3e-8 instead of 0; its worst error elsewhere is 1.1e-13"
    ),
    grid_description=(
        f"{_CORR_DESCRIPTION}: n in {{3, 4, 5, 10, 30}} with loc 0, sign 1, c in {{0.01, 0.3, 1, "
        "3, 30} and loc 10, sign -1, c in {0.3, 1, 3, 30}; whole-number samples with r = 1, -1 "
        "(n = 3 and 5) and 0 (n = 5); each with alternative -1 (less), 0 (two-sided) and 1 "
        "(greater). Two-sided only: n = 100 with loc 0, c 1 and 3; the n = 5, loc 0, c 1 "
        "samples times 1e-9, 1e-160, 1e-200, 1e100 and 1e200; and a constant sample (x, y, both, and x = 0.1 "
        "three times), where r is 0 / 0 (tagged pole)"
    ),
    grid=_pearsonr_grid,
    mpmath_fn=_mp_pearsonr,
    scipy_name="scipy.stats.pearsonr",
    scipy_fn=_sc_pearsonr,
    input_tags=_corr_tags,
)


def _pearsonr_near_grid() -> list[tuple[tuple[float, ...], tuple[float, ...]]]:
    points = [_corr_sample(n, 0.0, 1.0, d) for n in _CORR_N for d in _PEARSON_NEAR_D]
    return [*points, ((1.0, 2.0, 3.0), (1.0, 2.0, 3.0 + 1e-7))]


PEARSONR_NEAR = Spec(
    name="pearsonr_near",
    description=(
        "Two-sided p-value of Pearson's correlation (as pearsonr) for samples on a line but for "
        "a small deviation, 1 - r^2 from about 1e-17 to 1e-12"
    ),
    inputs=("x", "y"),
    outputs=("pvalue",),
    tolerance=5e-7,
    tolerance_reason=(
        "The p-value depends on the data through 1 - r^2, which the samples determine far "
        "better than r as a double does: rounding r costs 2^-53 / (1 - r^2) (everything where "
        "1 - r^2 is about 1e-16), while forming 1 - r^2 from the residuals of the regression "
        "line costs about 2^-53 / sqrt(1 - r^2). The bound of pearsonr's rule, "
        "max(kappa_p, 1) (kappa_t + n) 2^-53, is at most 4.8e-7 here (n = 30, d = 1e-8); 5e-7 is "
        "the smallest round value above it (tested, also with a plain double evaluation from "
        "the residuals). A dataset of its own, so that this limit does not loosen pearsonr's. "
        "SciPy fails every point: 0.28% to 4% off at c = 1e-6, and 0 or off by a factor of up to "
        "204 at c = 1e-8"
    ),
    grid_description=(
        f"{_CORR_DESCRIPTION}: n in {{3, 4, 5, 10, 30}}, loc 0, sign 1, c = 1e-6, 1e-7, 1e-8; and "
        "x = (1, 2, 3), y = (1, 2, 3 + 1e-7)"
    ),
    grid=_pearsonr_near_grid,
    mpmath_fn=lambda x, y: _mp_pearsonr(x, y, mpmath.mpf(0))[1],
    scipy_name="scipy.stats.pearsonr",
    scipy_fn=lambda x, y: _sc_pearsonr(x, y, 0.0)[1],
)

# Rank tests: only the order of the values matters. Untied samples as above;
# tied ones on a few levels, x_i = floor(5 v_i) and y_i = a x_i + floor(4 v'_i)
# with v, v' the two patterns on [0, 1); and the numbers 0..n-1 against
# themselves with the first two swapped, the closest to a perfect rank
# correlation that is not one.
_RANK_C = (0.3, 1.0, 3.0)
_RANK_TIED_A = (1.0, 0.0, -1.0)
_RANK_TIED_N = (4, 5, 10, 30)
_RANK_ZERO = ((1.0, 2.0, 3.0, 4.0), (2.0, 4.0, 1.0, 3.0))


def _rank_tied_sample(n: int, a: float) -> tuple[tuple, tuple]:
    x = tuple(float((7919 * i) % 1000 // 200) for i in range(n))
    return x, tuple(a * v + (5601 * i + 17) % 997 // 250 for i, v in enumerate(x))


def _rank_swapped_sample(n: int, sign: float) -> tuple[tuple, tuple]:
    x = tuple(float(i) for i in range(n))
    return x, tuple(sign * v + 0.0 for v in (x[1], x[0], *x[2:]))  # + 0.0: no -0.0


def _rank_pairs(sizes: tuple[int, ...]) -> list[tuple[tuple, tuple]]:
    pairs = [_corr_sample(n, 0.0, s, c) for n in sizes for s in (1.0, -1.0) for c in _RANK_C]
    return [*pairs, *_PEARSON_PERFECT, _RANK_ZERO]


def _spearmanr_grid() -> list[tuple[tuple[float, ...], tuple[float, ...], float]]:
    pairs = _rank_pairs(_CORR_N)
    pairs += [_rank_tied_sample(n, a) for n in _RANK_TIED_N for a in _RANK_TIED_A]
    points = [(x, y, alt) for x, y in pairs for alt in _TTEST_ALTERNATIVES]
    single = [_rank_swapped_sample(n, s) for n in (10, 30, 100) for s in (1.0, -1.0)]
    single += [_corr_sample(100, 0.0, 1.0, c) for c in (1.0, 3.0)]
    points.extend((x, y, 0.0) for x, y in [*single, *_CORR_CONSTANT])
    return points


def _mp_spearmanr(x: list[mpmath.mpf], y: list[mpmath.mpf], alternative: mpmath.mpf):
    # Pearson's r of the average ranks (doubled: r does not change), all whole numbers.
    sums = _corr_sums(_mwu_twice_ranks(x), _mwu_twice_ranks(y))
    return _mp_corr_test(sums, len(x), float(alternative))


def spearmanr_rounding_bound(x: tuple, y: tuple, alternative: float) -> float:
    """max(kappa_p, 1) n 2^-53: the ranks and every sum of them are whole or half
    numbers, exact in double arithmetic, 1 - rho^2 = (Sxx Syy - Sxy^2) / (Sxx Syy)
    included, so only the few rounded operations after that move t (counted
    generously by n, as for mannwhitneyu); kappa_p = |t f(t) / P|."""
    n = len(x)
    sxx, syy, sxy = _corr_sums(_mwu_twice_ranks(x), _mwu_twice_ranks(y))
    r2 = Fraction(sxy * sxy) / (sxx * syy)
    if r2 in (0, 1):
        return 0.0
    r = mpmath.sqrt(_mp_fraction(r2)) * (1 if sxy > 0 else -1)
    kappa_p = _corr_t_condition(r, r2, n, alternative)
    return float(max(kappa_p, 1) * n * mpmath.mpf(2) ** -53)


def _sc_spearmanr(x: list[float], y: list[float], alternative: float) -> tuple[float, float]:
    r = st.spearmanr(x, y, alternative=_TTEST_ALTERNATIVES[alternative])
    return float(r.statistic), float(r.pvalue)


_RANK_DESCRIPTION = (
    f"{_CORR_DESCRIPTION}: n in {{3, 4, 5, 10, 30}}, loc 0, sign +-1, c in {{0.3, 1, 3}} (no "
    "ties); the pearsonr samples with r = 1 and -1; x = (1, 2, 3, 4), y = (2, 4, 1, 3), where the "
    "coefficient is 0; tied samples "
    "x_i = floor((7919 i mod 1000) / 200), y_i = a x_i + floor((5601 i + 17 mod 997) / 250), "
    "n in {4, 5, 10, 30}, a in {1, 0, -1}"
)

SPEARMANR = Spec(
    name="spearmanr",
    description=(
        "Spearman's rank correlation: Pearson's r of the average ranks of two samples and its "
        "p-value from Student's t with n - 2 degrees of freedom at t = rho sqrt((n - 2) / "
        "(1 - rho^2)), 0 at |rho| = 1 (two-sided); alternative -1 less, 0 two-sided, 1 greater"
    ),
    inputs=("x", "y", "alternative"),
    outputs=("statistic", "pvalue"),
    tolerance=2e-12,
    tolerance_reason=(
        "For both outputs, by the rule of ttest_1samp. The ranks and all sums of them are whole "
        "or half numbers, exact in double arithmetic, and so is Sxx Syy - Sxy^2, the numerator "
        "of 1 - rho^2; only the few rounded operations after that move t, counted generously as "
        "n, and the p-value adds kappa_p = |t f(t) / P| (spearmanr_rounding_bound). The largest "
        "bound max(kappa_p, 1) n 2^-53 is 1.1e-12 (n = 100, two neighbours swapped); 2e-12 is the "
        "smallest round value above it (tested). Forming 1 - rho^2 from the rounded rho loses "
        "2^-53 / (1 - rho^2) instead, which the bound does not allow. SciPy is off "
        "at 8 points: rho = +-1 at n = 5, where its rho is 1 - 1.1e-16 and its p-value 1.4e-24 "
        "instead of 0, and the swapped samples of n = 30 and 100 (up to 4.7e-10); its worst error "
        "elsewhere is 2.5e-14"
    ),
    grid_description=(
        f"{_RANK_DESCRIPTION}; each with alternative -1 (less), 0 (two-sided) and 1 (greater). "
        "Two-sided only: 0..n-1 against +-(0..n-1 with the first two swapped), n in {10, 30, "
        "100}; n = 100, sign 1, c 1 and 3; and a constant sample (x, y, both, and x = 0.1 three "
        "times), where rho is 0 / 0 (tagged pole)"
    ),
    grid=_spearmanr_grid,
    mpmath_fn=_mp_spearmanr,
    scipy_name="scipy.stats.spearmanr",
    scipy_fn=_sc_spearmanr,
    input_tags=_corr_tags,
)

_KENDALL_VARIANTS = {0.0: "b", 1.0: "c"}


def _kendalltau_grid() -> list[tuple[tuple[float, ...], tuple[float, ...], float, float]]:
    points = [(x, y, 0.0, alt) for x, y in _rank_pairs(_CORR_N) for alt in _TTEST_ALTERNATIVES]
    tied = [_rank_tied_sample(n, a) for n in _RANK_TIED_N for a in _RANK_TIED_A]
    points += [(x, y, 0.0, alt) for x, y in tied for alt in _TTEST_ALTERNATIVES]
    # The p-value does not depend on the variant, so tau-c is tested two-sided only.
    points += [(x, y, 1.0, 0.0) for x, y in tied]
    points += [(*_rank_swapped_sample(n, s), 0.0, 0.0) for n in (10, 30) for s in (1.0, -1.0)]
    return points + [(x, y, 0.0, 0.0) for x, y in _CORR_CONSTANT]


def _kendall_ties(v: list) -> list[int]:
    counts = {}
    for a in v:
        counts[a] = counts.get(a, 0) + 1
    return list(counts.values())


def _kendall_s(x: list, y: list) -> int:
    """S = concordant - discordant pairs, by comparing every pair."""
    s = 0
    for (a, b), (c, d) in itertools.combinations(zip(x, y, strict=True), 2):
        s += ((a > c) - (a < c)) * ((b > d) - (b < d))
    return s


def _kendall_var_s(x: list, y: list) -> Fraction:
    """The null variance of S with ties of sizes t in x and u in y (Kendall 1970,
    Rank Correlation Methods, eq. 4.8), exactly:

        (n (n-1) (2n+5) - sum t (t-1) (2t+5) - sum u (u-1) (2u+5)) / 18
        + sum t (t-1) sum u (u-1) / (2 n (n-1))
        + sum t (t-1) (t-2) sum u (u-1) (u-2) / (9 n (n-1) (n-2))."""
    n = len(x)
    t, u = _kendall_ties(x), _kendall_ties(y)

    def five(v: list[int]) -> int:
        return sum(k * (k - 1) * (2 * k + 5) for k in v)

    def two(v: list[int]) -> int:
        return sum(k * (k - 1) for k in v)

    def three(v: list[int]) -> int:
        return sum(k * (k - 1) * (k - 2) for k in v)

    m = n * (n - 1)
    return (
        Fraction(m * (2 * n + 5) - five(t) - five(u), 18)
        + Fraction(two(t) * two(u), 2 * m)
        + Fraction(three(t) * three(u), 9 * m * (n - 2))
    )


def _mp_kendall_z(x: list, y: list) -> mpmath.mpf:
    s = _kendall_s(x, y)
    return s / mpmath.sqrt(_mp_fraction(_kendall_var_s(x, y)))


def _mp_kendalltau(x: list, y: list, variant: mpmath.mpf, alternative: mpmath.mpf):
    """(tau, p-value). tau-b = S / sqrt((n0 - n1) (n0 - n2)) with n0 = n (n - 1) / 2 pairs,
    n1 and n2 of them tied in x and in y (Kendall 1945); Stuart's tau-c =
    2 S / (n^2 (m - 1) / m) with m the smaller number of distinct values (Stuart 1953);
    the p-value from z = S / sqrt(var S) and the normal distribution."""
    n = len(x)
    s = _kendall_s(x, y)
    if variant == 0:
        pairs = [n * (n - 1) - sum(k * (k - 1) for k in _kendall_ties(v)) for v in (x, y)]
        tau = 2 * s / mpmath.sqrt(mpmath.mpf(pairs[0] * pairs[1]))
    else:
        m = min(len(_kendall_ties(x)), len(_kendall_ties(y)))
        tau = mpmath.mpf(2 * s * m) / (n * n * (m - 1))
    return tau, _mp_norm_tail(_mp_kendall_z(x, y), float(alternative))


def kendalltau_rounding_bound(x: tuple, y: tuple, variant: float, alternative: float) -> float:
    """max(kappa_p, 1) n 2^-53: S, the pair counts and the integers of var S are exact
    in double arithmetic, so only the few rounded operations after them move tau and
    z (counted generously by n, as for mannwhitneyu); kappa_p = |z phi(z) / P|."""
    z = _mp_kendall_z(x, y)
    kappa_p = abs(z * mpmath.npdf(z) / _mp_norm_tail(z, alternative))
    if alternative == 0:
        kappa_p *= 2
    return float(max(kappa_p, 1) * len(x) * mpmath.mpf(2) ** -53)


def _sc_kendalltau(
    x: list[float], y: list[float], variant: float, alternative: float
) -> tuple[float, float]:
    r = st.kendalltau(
        x,
        y,
        variant=_KENDALL_VARIANTS[variant],
        alternative=_TTEST_ALTERNATIVES[alternative],
        method="asymptotic",
    )
    return float(r.statistic), float(r.pvalue)


KENDALLTAU = Spec(
    name="kendalltau",
    description=(
        "Kendall's rank correlation tau (variant 0 tau-b, 1 Stuart's tau-c) of two samples and "
        "its p-value from the normal approximation z = S / sqrt(var S), S the concordant minus "
        "the discordant pairs, with the tie-corrected variance (scipy's method='asymptotic'); "
        "alternative -1 less, 0 two-sided, 1 greater"
    ),
    inputs=("x", "y", "variant", "alternative"),
    outputs=("statistic", "pvalue"),
    tolerance=5e-13,
    tolerance_reason=(
        "For both outputs, by the rule of ttest_1samp. S, the pair counts and the integers of "
        "var S are exact in double arithmetic; only the few rounded operations after them move "
        "tau and z, counted generously as n, and the p-value adds kappa_p = |z phi(z) / P| "
        "(kendalltau_rounding_bound). The largest bound max(kappa_p, 1) n 2^-53 is 2.1e-13 "
        "(n = 30, two neighbours swapped: z = 7.8); 5e-13 is the smallest round value above it (tested). SciPy's worst error is 8.1e-15"
    ),
    grid_description=(
        f"{_RANK_DESCRIPTION}; each with alternative -1 (less), 0 (two-sided) and 1 (greater), "
        "as tau-b, and the tied samples also as tau-c, two-sided. Two-sided tau-b only: 0..n-1 "
        "against +-(0..n-1 with the first two swapped), n in {10, 30}, and a constant sample "
        "(x, y, both, and x = 0.1 three times), where tau is 0 / 0 (tagged pole)"
    ),
    grid=_kendalltau_grid,
    mpmath_fn=_mp_kendalltau,
    scipy_name="scipy.stats.kendalltau(method='asymptotic')",
    scipy_fn=_sc_kendalltau,
    input_tags=_corr_tags,
)


# --- simple linear regression, sample skewness, geometric mean -------------------

# Samples from the patterns u_i and w_i of the correlation tests:
# x_i = loc + u_i, y_i = 2 + b u_i + c w_i. The slope is near b and the
# intercept near 2 - b loc, so neither is close to 0.
_LINREGRESS_N = (3, 4, 5, 10, 30)
_LINREGRESS_SHAPES = (
    (0.0, 1.0, (0.01, 0.3, 1.0, 3.0)),
    (10.0, -1.0, (0.3, 1.0, 3.0)),
)  # loc, b, c
# Whole numbers far from 0: x_i = loc + i, y_i = i + 6, i + 4 in turn.
_LINREGRESS_OFFSETS = (0.0, 1e2, 1e4, 1e6, 1e8, 1e10)
_LINREGRESS_SCALES = (1e-9, 1e-20, 1e-160, 1e-200, 1e100, 1e200)
# Exact lines in whole numbers: every residual is 0.
_LINREGRESS_LINES = (
    ((1.0, 2.0, 3.0), (2.0, 4.0, 6.0)),
    ((1.0, 2.0, 3.0, 4.0, 5.0), (9.0, 6.0, 3.0, 0.0, -3.0)),
    ((-2.0, -1.0, 0.0, 1.0, 2.0), (-1.0, 1.0, 3.0, 5.0, 7.0)),
)
# x constant: the slope is 0 / 0 (0.1: its rounded mean differs from it).
_LINREGRESS_CONSTANT = (
    ((2.0, 2.0, 2.0, 2.0, 2.0), (1.0, 3.0, 2.0, 5.0, 4.0)),
    ((0.1, 0.1, 0.1), (1.0, 2.0, 4.0)),
)


def _linregress_sample(n: int, loc: float, b: float, c: float) -> tuple[tuple, tuple]:
    u = _ttest_sample(n, 0.0)
    w = [((5601 * i + 17) % 997 - 498) / 1000 for i in range(n)]
    return tuple(loc + a for a in u), tuple(2.0 + b * a + c * e for a, e in zip(u, w, strict=True))


def _linregress_grid() -> list[tuple[tuple[float, ...], tuple[float, ...]]]:
    points = [
        _linregress_sample(n, loc, b, c)
        for n in _LINREGRESS_N
        for loc, b, cs in _LINREGRESS_SHAPES
        for c in cs
    ]
    points += [_linregress_sample(100, 0.0, 1.0, c) for c in (1.0, 3.0)]
    for n in (10, 30):
        y = tuple(float(i + 5 + (-1) ** i) for i in range(n))
        points += [(tuple(loc + i for i in range(n)), y) for loc in _LINREGRESS_OFFSETS]
    x, y = _linregress_sample(10, 0.0, 1.0, 1.0)
    for s in _LINREGRESS_SCALES:
        points.append((x, tuple(s * v for v in y)))
        points.append((tuple(s * v for v in x), y))
    return [*points, *_LINREGRESS_LINES, *_LINREGRESS_CONSTANT]


def _linregress_tags(x: tuple, _y: tuple) -> list[str]:
    return [POLE] if len(set(x)) == 1 else []


def _mp_linregress(x: list[mpmath.mpf], y: list[mpmath.mpf]):
    """(slope, intercept, r, p-value, stderr, intercept_stderr) of the least-squares line,
    from the exact sums S (Draper and Smith 1998, Applied Regression Analysis,
    sections 1.2 to 1.4): b = Sxy / Sxx, a = mean y - b mean x,
    stderr^2 = (Syy - Sxy^2 / Sxx) / ((n - 2) Sxx) and
    intercept_stderr^2 = stderr^2 sum(x^2) / n; r and the p-value (slope 0,
    Student's t with n - 2 degrees of freedom at b / stderr) are pearsonr's."""
    n = len(x)
    sums = _corr_sums(x, y)  # n Sxx, n Syy, n Sxy
    sxx, syy, sxy = sums
    xs, ys = [Fraction(float(v)) for v in x], [Fraction(float(v)) for v in y]
    slope = sxy / sxx
    intercept = (sum(ys) - slope * sum(xs)) / n
    var = (syy - sxy * slope) / ((n - 2) * sxx)
    r, pvalue = _mp_corr_test(sums, n, 0.0)
    return (
        _mp_fraction(slope),
        _mp_fraction(intercept),
        r,
        pvalue,
        mpmath.sqrt(_mp_fraction(var)),
        mpmath.sqrt(_mp_fraction(var * sum(v * v for v in xs) / n)),
    )


def linregress_rounding_bounds(x: tuple, y: tuple) -> tuple[float, ...]:
    """What a careful double-precision method may lose in each output of linregress.

    With dx, dy the deviations from the means, e the residuals and RSS = sum e^2,
    each output f has the condition number kappa_f = sum |dx_i df/dx_i| +
    sum |dy_i df/dy_i|, relative to |f|, in the deviations: rounding the means moves all
    deviations together, which changes the slope, r and the residual sum only
    to second order, so the distance of the data from 0 does not count.

        db/dy_i = dx_i / Sxx,             db/dx_i = (dy_i - 2 b dx_i) / Sxx
        d log se/dy_i = e_i / RSS,        d log se/dx_i = -b e_i / RSS - dx_i / Sxx

    The bounds are (kappa + n) 2^-53 for the slope and stderr, n more for
    intercept_stderr (which adds sum x^2), pearsonr's rule for r and the p-value, and
    (n mean|y| + |b| mean|x| (kappa_b + 2 n)) 2^-53 / |a| for the intercept. All
    0 for exact lines in whole numbers, where every operation is exact (tested)."""
    n = len(x)
    xs, ys = [Fraction(v) for v in x], [Fraction(v) for v in y]
    mx, my = sum(xs) / n, sum(ys) / n
    dx, dy = [v - mx for v in xs], [v - my for v in ys]
    sxx, syy = sum(v * v for v in dx), sum(v * v for v in dy)
    sxy = sum(a * b for a, b in zip(dx, dy, strict=True))
    b = sxy / sxx
    a = my - b * mx
    e = [q - b * p for p, q in zip(dx, dy, strict=True)]
    rss = sum(v * v for v in e)
    if rss == 0:
        return (0.0,) * 6
    pairs = list(zip(dx, dy, e, strict=True))
    kappa_b = sum(abs(q * p) + abs(p * (q - 2 * b * p)) for p, q, _ in pairs) / sxx / abs(b)
    kappa_se = sum(abs(q * v) / rss + abs(p * (b * v / rss + p / sxx)) for p, q, v in pairs)
    # dr/dy_i = (dx_i - (Sxy / Syy) dy_i) / sqrt(Sxx Syy), dr/dx_i likewise, over |r|.
    kappa_r = sum(abs(q * (p - sxy / syy * q)) + abs(p * (q - b * p)) for p, q, _ in pairs) / abs(
        sxy
    )
    r2 = sxy * sxy / (sxx * syy)
    r = mpmath.sqrt(_mp_fraction(r2)) * (1 if sxy > 0 else -1)
    kappa_p = max(_corr_t_condition(r, r2, n, 0.0), 1)
    mean_x, mean_y = sum(abs(v) for v in xs) / n, sum(abs(v) for v in ys) / n
    bounds = (
        kappa_b + n,
        (n * mean_y + abs(b) * mean_x * (kappa_b + 2 * n)) / abs(a),
        kappa_r + n,
        kappa_p * _mp_fraction(kappa_r / (1 - r2) + n),
        kappa_se + n,
        kappa_se + 2 * n,
    )
    return tuple(float(v) * 2.0**-53 for v in bounds)


def _sc_linregress(x: list[float], y: list[float]) -> tuple[float, ...]:
    if len(set(x)) == 1:
        return (math.nan,) * 6  # SciPy raises ValueError: all x values are identical
    r = st.linregress(x, y)
    return tuple(
        float(v) for v in (r.slope, r.intercept, r.rvalue, r.pvalue, r.stderr, r.intercept_stderr)
    )


# Samples x_i = loc + u_i + s u_i^2 with the skewtest pattern u_i, an outlier of
# 50 at the first value for s = None.
_SKEW_G1_N = (3, 5, 10, 30, 100)
_SKEW_G1_S = (-3.0, 0.3, 3.0, None)
_SKEW_G1_LOC = (10.0, 1e4, 1e8)
_SKEW_G1_BASE = (0.0, 1.0, 10.0)
_SKEW_G1_SCALES = (1e-200, 1e-160, 1e-110, 1e-100, 1e-9, 1e100, 1e110, 1e200)
# Constant samples: 0 / 0 (0.1: its rounded mean differs from it).
_SKEW_G1_CONSTANT = ((5.0,) * 10, (0.1,) * 3, (-7.0,))


def _skew_sample(n: int, loc: float, s: float | None) -> tuple[float, ...]:
    u = _ttest_sample(n, 0.0)
    if s is None:
        return tuple(loc + v + (50.0 if i == 0 else 0.0) for i, v in enumerate(u))
    return tuple(loc + v + s * v * v for v in u)


def _skew_samples(locs: tuple[float, ...]) -> list[tuple[float, ...]]:
    return [_skew_sample(n, loc, s) for n in _SKEW_G1_N for loc in locs for s in _SKEW_G1_S]


def _skew_grid() -> list[tuple[tuple[float, ...]]]:
    points = _skew_samples((0.0,))
    points += [_SKEW_G1_BASE, (-2.0, -1.0, 0.0, 1.0, 2.0)]
    points += [tuple(s * v for v in _SKEW_G1_BASE) for s in _SKEW_G1_SCALES]
    points += [tuple(s * v for v in _skew_sample(10, 0.0, 0.3)) for s in _SKEW_G1_SCALES]
    return [(x,) for x in [*points, *_SKEW_G1_CONSTANT]]


def _skew_tags(x: tuple) -> list[str]:
    return [POLE] if len(set(x)) == 1 else []


def _skew_moments(x: list) -> tuple[Fraction, Fraction, list[Fraction]]:
    """The biased central moments m2 and m3 and the deviations, exactly."""
    xs = [Fraction(float(v)) for v in x]
    n = len(xs)
    mean = sum(xs) / n
    d = [v - mean for v in xs]
    return sum(v * v for v in d) / n, sum(v * v * v for v in d) / n, d


def _mp_skew(x: list[mpmath.mpf]) -> mpmath.mpf:
    """g1 = m3 / m2^(3/2) (Joanes and Gill 1998) from the exact moments."""
    m2, m3, _ = _skew_moments(x)
    sign = (m3 > 0) - (m3 < 0)
    return sign * mpmath.sqrt(_mp_fraction(m3 * m3 / (m2 * m2 * m2)))


def skew_rounding_bound(x: tuple[float, ...]) -> float:
    """(kappa + n) 2^-53: what a careful double-precision method may lose in g1.

    kappa = sum |d_i dg1/dx_i| / |g1| with d the deviations from the mean and
    dg1/dx_i = (3 / n) (d_i^2 - m2 - (m3 / m2) d_i) / m2^(3/2). The rounded mean moves
    all deviations together by up to 2^-53 |mean|, which a second pass (subtracting the
    mean of the deviations) removes, so the distance of the data from 0 does
    not count. 0 where g1 is exactly 0 (whole numbers, every operation exact)."""
    m2, m3, d = _skew_moments(x)
    if m3 == 0:
        return 0.0
    n = len(x)
    kappa = 3 * sum(abs(v * (v * v - m2 - m3 / m2 * v)) for v in d) / n / abs(m3)
    return float(kappa + n) * 2.0**-53


# Kurtosis. The samples are skew's, from n = 4 on: with 3 values m4 / m2^2 is 3/2 whatever
# they are. The fourth powers over- and underflow from about 1e77 and 1e-81 on.
_KURTOSIS_N = (4, 5, 10, 30, 100)
_KURTOSIS_BASE = (0.0, 1.0, 2.0, 10.0)
_KURTOSIS_SCALES = (1e-200, 1e-160, 1e-90, 1e-70, 1e-9, 1e70, 1e90, 1e200)
_KURTOSIS_CONSTANT = ((5.0,) * 10, (0.1,) * 6, (-7.0,) * 5)


def _kurtosis_samples(locs: tuple[float, ...]) -> list[tuple[float, ...]]:
    return [_skew_sample(n, loc, s) for n in _KURTOSIS_N for loc in locs for s in _SKEW_G1_S]


def _kurtosis_grid() -> list[tuple[tuple[float, ...]]]:
    points = _kurtosis_samples((0.0,))
    points += [_KURTOSIS_BASE, (-2.0, -1.0, 0.0, 1.0, 2.0)]
    points += [tuple(s * v for v in _KURTOSIS_BASE) for s in _KURTOSIS_SCALES]
    points += [tuple(s * v for v in _skew_sample(10, 0.0, 0.3)) for s in _KURTOSIS_SCALES]
    return [(x,) for x in [*points, *_KURTOSIS_CONSTANT]]


def _mp_kurtosis(x: list[mpmath.mpf]) -> mpmath.mpf:
    """b2 = m4 / m2^2 (Joanes and Gill 1998) from the exact moments."""
    m2, _, d = _skew_moments(x)
    return _mp_fraction(sum(v**4 for v in d) / len(d) / m2**2)


def kurtosis_rounding_bound(x: tuple[float, ...]) -> float:
    """(kappa + n) 2^-53: what a careful double-precision method may lose in b2.

    kappa = sum |d_i db2/dx_i| / b2 with d the deviations from the mean and db2/dx_i =
    (4 / n) (d_i^3 - m3 - (m4 / m2) d_i) / m2^2. As for skew, the rounded mean does not
    count, because a second pass removes its error."""
    m2, m3, d = _skew_moments(x)
    n = len(d)
    m4 = sum(v**4 for v in d) / n
    kappa = 4 * sum(abs(v * (v**3 - m3 - m4 / m2 * v)) for v in d) / n / m4
    return float(kappa + n) * 2.0**-53


# Geometric means. The sample is x repeated `repeats` times, so long samples
# (up to 10^6 values) need only their short pattern in the data; the geometric
# mean does not change.
_GMEAN_REPEATS = (1.0, 100.0, 1e4, 1e5)
_GMEAN_SAMPLES = (
    (3.0,),
    (1.0, 2.0, 4.0),
    (0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7),
    (1.0, 10.0, 100.0, 1000.0, 1e4),
    (1e-90, 1e-60, 1e-3),
    (1e60, 3e70, 7e89),
    (1e-80, 1e80, 5.0),
)
_GMEAN_WIDE_SAMPLES = (
    (1e300,),
    (1e-300,),
    (1e200, 2e200, 3e250),
    (1e-200, 2e-200, 3e-250),
    (1e-300, 1e300, 7.0),
    (5e-324, 1e-310, 3e-308),
    (1e307, 1e308, 1.5e308),
)
_GMEAN_ZERO = ((0.0, 1.0, 2.0), (0.0,), (0.0, 1e300))
_GMEAN_NEGATIVE = ((-1.0, 2.0, 3.0), (-2.0, -8.0))


def _gmean_grid() -> list[tuple[tuple[float, ...], float]]:
    points = [(x, k) for x in _GMEAN_SAMPLES for k in _GMEAN_REPEATS]
    points += [(_ttest_sample(n, 1.0), 1.0) for n in (10, 30, 100)]
    points += [((3.0,), 1e6), (_GMEAN_SAMPLES[2], 1e6)]
    return points + [(x, 1.0) for x in (*_GMEAN_ZERO, *_GMEAN_NEGATIVE)]


def _gmean_tags(x: tuple, _repeats: float) -> list[str]:
    # The logarithm of a negative value is undefined.
    return [POLE] if min(x) < 0 else []


def _mp_gmean(x: list[mpmath.mpf], _repeats: mpmath.mpf) -> mpmath.mpf:
    """exp(mean of log x_i); 0 if a value is 0. Repeating the sample changes nothing."""
    if 0 in x:
        return mpmath.mpf(0)
    return mpmath.exp(mpmath.fsum(mpmath.log(v) for v in x) / len(x))


def gmean_rounding_bound(x: tuple[float, ...], _repeats: float) -> float:
    """(4 L + 2) 2^-53 with L = mean |log x_i|: what a careful double-precision method
    may lose. The logarithms, good to one unit in the last place, cost 2 L 2^-53, their
    sum (compensated or pairwise, so not growing with the length) and the
    division by n another L 2^-53 each, exp turns these absolute errors into
    relative ones and adds one unit in the last place. 0 for a sample with a 0."""
    if min(x) == 0:
        return 0.0
    size = mpmath.fsum(abs(mpmath.log(v)) for v in x) / len(x)
    return float(4 * size + 2) * 2.0**-53


def _sc_gmean(x: list[float], repeats: float) -> float:
    return float(st.gmean(np.tile(x, int(repeats))))


LINREGRESS = Spec(
    name="linregress",
    description=(
        "Simple linear regression y = intercept + slope x by least squares: slope, intercept, "
        "correlation coefficient r, two-sided p-value of slope = 0 (Student's t with n - 2 "
        "degrees of freedom) and the standard errors of slope and intercept"
    ),
    inputs=("x", "y"),
    outputs=("slope", "intercept", "rvalue", "pvalue", "stderr", "intercept_stderr"),
    tolerance=1e-12,
    tolerance_reason=(
        "For every output. The inputs are exact, and rounding the two means moves all deviations "
        "from them together, which changes the slope, r and the residual sum only to second "
        "order; so what a careful method loses depends on the deviations, not on how far the data "
        "lie from 0. It is off by up to about (kappa + n) 2^-53 with kappa each output's relative "
        "condition number in the deviations, the p-value by kappa_p = |t f(t) / P| times that "
        "(linregress_rounding_bounds). The largest bounds on this grid are 1.2e-14 for the slope "
        "and r, 3.3e-14 for the intercept, 4.3e-14 for the standard errors and 5.8e-13 for the "
        "p-value (n = 30, c = 0.01, P = 1e-57); 1e-12 is the smallest round value above all of "
        "them, as for pearsonr (tested, also with a plain double evaluation from the residuals). "
        "In the exact lines every sum is exact in double arithmetic, so the standard errors and "
        "the p-value are exactly 0 there. SciPy is off at 14 points: standard errors and p-value "
        "for c = 0.01 (up to 1.4e-11 and 8.9e-11, from 1 - r^2), every scale of 1e-160, 1e-200 "
        "and 1e200, and the p-value of the exact lines (up to 9.0e-11 instead of 0)"
    ),
    grid_description=(
        "x_i = loc + u_i, y_i = 2 + b u_i + c w_i with u_i = ((7919 i) mod 1000 - 500) / 1000 and "
        "w_i = ((5601 i + 17) mod 997 - 498) / 1000, i = 0..n-1: n in {3, 4, 5, 10, 30} with loc 0, "
        "b 1, c in {0.01, 0.3, 1, 3} and loc 10, b -1, c in {0.3, 1, 3}; n = 100, loc 0, b 1, c 1 and 3; x_i = loc + i, "
        "y_i = i + 5 + (-1)^i for n = 10 and 30, loc = 0, 1e2, 1e4, 1e6, 1e8, 1e10; the n = 10, loc 0, "
        "c 1 sample with y, or x, times 1e-9, 1e-20, 1e-160, 1e-200, 1e100, 1e200; three exact "
        "lines in whole numbers; and x constant (2 five times, 0.1 three times), where the slope is 0 / 0 (tagged pole)"
    ),
    grid=_linregress_grid,
    mpmath_fn=_mp_linregress,
    scipy_name="scipy.stats.linregress",
    scipy_fn=_sc_linregress,
    input_tags=_linregress_tags,
)

SKEW = Spec(
    name="skew",
    description=(
        "Sample skewness g1 = m3 / m2^(3/2) with the biased central moments (scipy's default, "
        "bias=True)"
    ),
    inputs=("x",),
    tolerance=1e-13,
    tolerance_reason=(
        "A careful method (deviations from the mean, corrected by their own mean, and sums of n "
        "rounded terms) is off by up to about (kappa + n) 2^-53 with kappa the relative condition "
        "number of g1 in the deviations (skew_rounding_bound). The largest bound on this grid is "
        "1.3e-14 (n = 100, s = 0.3); 1e-13, the usual tolerance, is above it (tested, also with a "
        "plain double evaluation that scales the sample first). For the symmetric sample every "
        "operation is exact and so is the 0. SciPy is off at 10 points: NaN for the samples times "
        "1e-200, 1e-160, 1e-110, 1e110 and 1e200, where the cubes underflow or overflow; its "
        "worst error elsewhere is 9.7e-16"
    ),
    grid_description=(
        "x_i = u_i + s u_i^2 with u_i = ((7919 i) mod 1000 - 500) / 1000, i = 0..n-1, s in {-3, "
        "0.3, 3}, and u_i with 50 added to the first value: n in {3, 5, 10, 30, 100}; (0, 1, 10); "
        "(-2, -1, 0, 1, 2), where g1 is 0; (0, 1, 10) and the n = 10, s = 0.3 sample times "
        "1e-200, 1e-160, 1e-110, 1e-100, 1e-9, 1e100, 1e110, 1e200; and constant samples (5 ten "
        "times, 0.1 three times, -7 once), where g1 is 0 / 0 (tagged pole)"
    ),
    grid=_skew_grid,
    mpmath_fn=_mp_skew,
    scipy_name="scipy.stats.skew",
    scipy_fn=lambda x: float(st.skew(x)),
    input_tags=_skew_tags,
)

SKEW_OFFSET = Spec(
    name="skew_offset",
    description="Sample skewness g1 (as skew) of samples far from 0 compared with their spread",
    inputs=("x",),
    tolerance=1e-13,
    tolerance_reason=(
        "As for skew: the inputs are exact, and the error of the rounded mean, up to 2^-53 "
        "|mean|, is removed by subtracting the mean of the deviations as well, so the distance "
        "from 0 costs nothing that double precision forces (the reason logit's allowance was "
        "overruled, docs/judgment-calls-review.md). The largest bound of skew_rounding_bound is "
        "1.3e-14 (n = 100, loc = 10, s = 0.3; tested, also with a plain double evaluation). A "
        "method that uses the rounded mean as it is loses about 3 |mean| 2^-53 / (sd |g1|). A "
        "dataset of its own, so that this loss is seen apart from skew's results. SciPy is such a "
        "method and fails 33 points, by up to 2.1e-6 at loc = 1e8"
    ),
    grid_description=(
        "x_i = loc + u_i + s u_i^2 with u_i = ((7919 i) mod 1000 - 500) / 1000, i = 0..n-1, s in "
        "{-3, 0.3, 3}, and loc + u_i with 50 added to the first value: n in {3, 5, 10, 30, 100}, "
        "loc in {10, 1e4, 1e8}"
    ),
    grid=lambda: [(x,) for x in _skew_samples(_SKEW_G1_LOC)],
    mpmath_fn=_mp_skew,
    scipy_name="scipy.stats.skew",
    scipy_fn=lambda x: float(st.skew(x)),
)

KURTOSIS = Spec(
    name="kurtosis",
    description=(
        "Sample kurtosis b2 = m4 / m2^2 with the biased central moments (Pearson's definition, "
        "3 for a normal distribution: scipy's fisher=False, bias=True)"
    ),
    inputs=("x",),
    tolerance=1e-13,
    tolerance_reason=(
        "As for skew: a careful method is off by up to about (kappa + n) 2^-53 with kappa the "
        "relative condition number of b2 in the deviations (kurtosis_rounding_bound). The largest "
        "bound on this grid is 1.2e-14 (n = 100, s = 3); 1e-13, the usual tolerance, is above it (tested, also with "
        "a plain double evaluation that scales the sample first). b2 is at least 1; the excess b2 "
        "- 3, scipy's default, passes through 0, where a relative error is no fair measure. SciPy "
        "fails 10 points: NaN for the samples times 1e-200, 1e-160, 1e-90, 1e90 and 1e200, where the "
        "fourth powers underflow or overflow; its worst error elsewhere is 8.8e-16"
    ),
    grid_description=(
        "x_i = u_i + s u_i^2 with u_i = ((7919 i) mod 1000 - 500) / 1000, i = 0..n-1, s in {-3, "
        "0.3, 3}, and u_i with 50 added to the first value: n in {4, 5, 10, 30, 100}; (0, 1, 2, 10); "
        "(-2, -1, 0, 1, 2); (0, 1, 2, 10) and the n = 10, s = 0.3 sample times 1e-200, 1e-160, "
        "1e-90, 1e-70, 1e-9, 1e70, 1e90, 1e200; and constant samples (5 ten times, 0.1 six times, "
        "-7 five times), where b2 is 0 / 0 (tagged pole)"
    ),
    grid=_kurtosis_grid,
    mpmath_fn=_mp_kurtosis,
    scipy_name="scipy.stats.kurtosis",
    scipy_fn=lambda x: float(st.kurtosis(x, fisher=False)),
    input_tags=_skew_tags,
)

KURTOSIS_OFFSET = Spec(
    name="kurtosis_offset",
    description="Sample kurtosis b2 (as kurtosis) of samples far from 0 compared with their spread",
    inputs=("x",),
    tolerance=1e-13,
    tolerance_reason=(
        "As for skew_offset: the inputs are exact and a second pass over the data removes the "
        "error of the rounded mean, so the distance from 0 costs nothing that double precision "
        "forces. The largest bound of kurtosis_rounding_bound is 1.2e-14 (n = 100, s = 3; tested, also with a plain "
        "double evaluation). SciPy uses the rounded mean as it is and fails "
        "33 points, by up to 1.2e-7 at loc = 1e8"
    ),
    grid_description=(
        "x_i = loc + u_i + s u_i^2 with u_i = ((7919 i) mod 1000 - 500) / 1000, i = 0..n-1, s in "
        "{-3, 0.3, 3}, and loc + u_i with 50 added to the first value: n in {4, 5, 10, 30, 100}, "
        "loc in {10, 1e4, 1e8}"
    ),
    grid=lambda: [(x,) for x in _kurtosis_samples(_SKEW_G1_LOC)],
    mpmath_fn=_mp_kurtosis,
    scipy_name="scipy.stats.kurtosis",
    scipy_fn=lambda x: float(st.kurtosis(x, fisher=False)),
)

GMEAN = Spec(
    name="gmean",
    description=(
        "Geometric mean exp(mean of log x_i) of the sample x repeated `repeats` times (which does "
        "not change it)"
    ),
    inputs=("x", "repeats"),
    tolerance=1e-13,
    tolerance_reason=(
        "A careful method (logarithms and exp good to one unit in the last place, a compensated "
        "or pairwise sum) is off by up to about (4 L + 2) 2^-53 with L = mean |log x_i|, however "
        "long the sample (gmean_rounding_bound). The largest bound on this grid is 7.6e-14 "
        "(values 1e60 to 7e89); 1e-13 is the smallest round value above it (tested, also with a "
        "plain double evaluation). SciPy's worst error is 4.4e-14"
    ),
    grid_description=(
        "x = (3), (1, 2, 4), (0.1, 0.2, ..., 0.7), (1, 10, ..., 1e4), (1e-90, 1e-60, 1e-3), "
        "(1e60, 3e70, 7e89), (1e-80, 1e80, 5) repeated 1, 100, 1e4 and 1e5 times, the first and "
        "third also 1e6 times; x_i = 1 + ((7919 i) mod 1000 - 500) / 1000 for n = 10, 30, 100; "
        "samples with a 0, whose geometric mean is 0; and samples with a negative value, where "
        "the logarithm is undefined (tagged pole)"
    ),
    grid=_gmean_grid,
    mpmath_fn=_mp_gmean,
    scipy_name="scipy.stats.gmean",
    scipy_fn=_sc_gmean,
    input_tags=_gmean_tags,
)

GMEAN_WIDE = Spec(
    name="gmean_wide",
    description=("Geometric mean, as gmean, of values near the ends of the double range"),
    inputs=("x", "repeats"),
    tolerance=5e-13,
    tolerance_reason=(
        "As for gmean; |log x_i| reaches 744 here, and the largest bound (4 L + 2) 2^-53 is "
        "3.3e-13 (subnormal values); 5e-13 is the smallest round value above it (tested, also "
        "with a plain double evaluation). A dataset of its own, so that this limit does not "
        "loosen gmean's. SciPy's worst error is 2.0e-13"
    ),
    grid_description=(
        "x = (1e300), (1e-300), (1e200, 2e200, 3e250), (1e-200, 2e-200, 3e-250), (1e-300, 1e300, "
        "7), (5e-324, 1e-310, 3e-308), (1e307, 1e308, 1.5e308), each repeated 1, 100, 1e4 and 1e5 "
        "times"
    ),
    grid=lambda: [(x, k) for x in _GMEAN_WIDE_SAMPLES for k in _GMEAN_REPEATS],
    mpmath_fn=_mp_gmean,
    scipy_name="scipy.stats.gmean",
    scipy_fn=_sc_gmean,
    input_tags=_gmean_tags,
)


# --- hypothesis tests: contingency tables, two samples, signed ranks --------------

# r x c tables of whole numbers, row by row: o_i = round(base (1 + delta z_i)) with the
# t-test pattern z_i.
_CONTINGENCY_SHAPES = ((2, 2), (2, 3), (3, 3), (4, 5), (10, 3))  # rows, columns
_CONTINGENCY_SIZES = ((10, 0.5), (10, 1.5), (1000, 0.05), (1000, 0.3), (10**5, 0.01), (10**5, 0.03))
# 2 x 2 tables with some |O - E| < 1/2, where Yates' correction is limited to |O - E|,
# next to some where it is not.
_CONTINGENCY_SMALL = (
    (10, 10, 10, 10), (7, 8, 8, 9), (24, 1, 1, 0), (12, 11, 11, 12), (13, 10, 10, 13), (3, 0, 0, 3),
    (1, 0, 0, 1), (0, 5, 7, 3), (2, 1, 1, 2),
)  # fmt: skip
# Rows proportional to each other: every O = E, statistic 0, p-value 1.
_CONTINGENCY_INDEPENDENT = (((10, 20, 30, 60), 2), ((2, 4, 6, 3, 6, 9), 3))
# A row or column of zeros: E = 0 there, 0 / 0.
_CONTINGENCY_EMPTY = (
    ((0, 0, 3, 4), 2), ((5, 0, 7, 0), 2), ((3, 0, 5, 4, 0, 2, 6, 0, 1), 3), ((0, 0, 0, 0), 2),
)  # fmt: skip
# Two groups of m + 1 and m + 7 with the same success rate a / (m + 1), except for k more
# in the second: E is no double, and |O - E| is about k / 2.
_CONTINGENCY_NEAR = (
    (10**6, 10**5, 100), (10**6, 10**5, 10), (10**6, 5 * 10**5, 1), (10**6, 3, 1),
    (10**8, 10**7, 1000), (10**8, 10**7, 10), (10**8, 5 * 10**7, 1), (10**9, 10**8, 100),
)  # fmt: skip


def _contingency_grid() -> list[tuple[tuple[float, ...], float, float]]:
    points = []
    for rows, columns in _CONTINGENCY_SHAPES:
        z = _ttest_sample(rows * columns, 0.0)
        for base, delta in _CONTINGENCY_SIZES:
            table = tuple(float(round(base * (1 + delta * v))) for v in z)
            corrections = (0.0, 1.0) if rows == columns == 2 else (0.0,)
            points += [(table, float(columns), c) for c in corrections]
    # The correction is for 2 x 2 tables only: it changes nothing here.
    points += [(t, k, 1.0) for t, k, _ in points if len(t) == 6][:2]
    points += [(tuple(map(float, t)), 2.0, c) for t in _CONTINGENCY_SMALL for c in (0.0, 1.0)]
    for t, columns in (*_CONTINGENCY_INDEPENDENT, *_CONTINGENCY_EMPTY):
        points.append((tuple(map(float, t)), float(columns), 0.0))
    return [*points, ((0.0, 0.0, 3.0, 4.0), 2.0, 1.0)]


def _contingency_near_grid() -> list[tuple[tuple[float, ...], float, float]]:
    tables = []
    for m, a, k in _CONTINGENCY_NEAR:
        b = round(Fraction(a * (m + 7), m + 1)) + k
        tables.append(tuple(map(float, (a, m + 1 - a, b, m + 7 - b))))
    return [(t, 2.0, c) for t in tables for c in (0.0, 1.0)]


def _contingency_margins(table: tuple, columns: float) -> tuple[list[int], list[int]]:
    o, c = [int(v) for v in table], int(columns)
    return [sum(o[i : i + c]) for i in range(0, len(o), c)], [sum(o[j::c]) for j in range(c)]


def _contingency_tags(table: tuple, columns: float, _correction: float) -> list[str]:
    rows, cols = _contingency_margins(table, columns)
    return [POLE] if 0 in rows or 0 in cols else []


def _contingency_statistic(table: tuple, columns: float, correction: float) -> tuple[Fraction, int]:
    """(statistic, degrees of freedom), exactly: with O the counts, R and C the row and
    column sums, N the total and D = |O N - R C| (a whole number), the sum over all cells of
    (D - Y)^2 / (N R C) (Pearson 1900), Y = min(N / 2, D) with Yates' correction (Yates
    1934; SciPy and R limit it to |O - E| = D / N), which applies to 1 degree of freedom only."""
    rows, cols = _contingency_margins(table, columns)
    n, dof = sum(rows), (len(rows) - 1) * (len(cols) - 1)
    total = Fraction(0)
    for k, o in enumerate(table):
        rc = rows[k // len(cols)] * cols[k % len(cols)]
        d = Fraction(abs(int(o) * n - rc))
        if correction != 0 and dof == 1:
            d -= min(Fraction(n, 2), d)
        total += d * d / (n * rc)
    return total, dof


def _mp_chi2_contingency(table: list[mpmath.mpf], columns: mpmath.mpf, correction: mpmath.mpf):
    stat, dof = _contingency_statistic(table, columns, correction)
    x = _mp_fraction(stat)
    return x, _mp_gamma_sf(mpmath.mpf(dof) / 2, x / 2)


def contingency_rounding_bound(table: tuple, columns: float, correction: float) -> float:
    """max(kappa_p, 1) (k + 4) 2^-53 for k cells: what a careful method may lose. The
    differences D are whole numbers, so nothing cancels; each term costs 4 rounded operations and
    the sum k; kappa_p = |x f(x) / Q| is the p-value's condition number in the statistic x."""
    stat, dof = _contingency_statistic(table, columns, correction)
    if stat == 0:
        return 0.0
    kappa_p = gamma_sf_condition(mpmath.mpf(dof) / 2, _mp_fraction(stat) / 2)
    return float(max(kappa_p, 1) * (len(table) + 4)) * 2.0**-53


def _sc_chi2_contingency(table: list[float], columns: float, correction: float):
    c = int(columns)
    if _contingency_tags(table, columns, correction):
        return math.nan, math.nan  # SciPy raises ValueError (NaN if every count is 0)
    observed = np.array(table).astype(np.int64).reshape(-1, c)
    r = st.chi2_contingency(observed, correction=correction != 0)
    return float(r.statistic), float(r.pvalue)


# Two samples x_i = loc + u_i and y_i = loc + d + s w_i with the patterns u_i and w_i of
# linregress, both repeated `repeats` times: long samples need only their short patterns.
_TTEST_IND_SIZES = ((2, 3), (5, 8), (30, 10), (30, 30))
_TTEST_IND_SHAPES = ((0.01, 1.0), (0.3, 1.0), (0.3, 10.0), (3.0, 1.0))  # d, s
_TTEST_IND_LONG = ((20.0, 0.003), (20.0, 0.1), (200.0, 0.003), (200.0, 0.03), (2000.0, 0.05))
_TTEST_IND_SCALES = (1e-9, 1e-70, 1e-90, 1e-160, 1e-200, 1e70, 1e90, 1e160, 1e200)
_TTEST_IND_OFFSETS = (1e4, 1e8)
# Whole numbers with equal means (t = 0, p = 1), and one constant sample.
_TTEST_IND_EXACT = (
    ((1.0, 2.0, 3.0), (0.0, 2.0, 4.0)),
    ((2.0, 2.0, 2.0, 2.0), (1.0, 3.0, 2.5, 4.0, 6.0)),
    ((1.0, 3.0, 2.5, 4.0, 6.0), (0.1, 0.1, 0.1)),
)
# Both constant and equal: 0 / 0 (0.1: its rounded mean differs from it).
_TTEST_IND_CONSTANT = (((2.0,) * 5, (2.0,) * 4), ((0.1,) * 3, (0.1,) * 3), ((0.1,) * 3, (0.1,) * 4))


def _ttest_ind_samples(n1: int, n2: int, loc: float, d: float, s: float) -> tuple[tuple, tuple]:
    w = [((5601 * i + 17) % 997 - 498) / 1000 for i in range(n2)]
    return _ttest_sample(n1, loc), tuple(loc + d + s * v for v in w)


def _ttest_ind_long() -> list[tuple[tuple, tuple, float]]:
    return [(*_ttest_ind_samples(10, 15, 0.0, d, 1.0), k) for k, d in _TTEST_IND_LONG]


def _ttest_ind_scaled() -> list[tuple[tuple, tuple, float]]:
    x, y = _ttest_ind_samples(5, 8, 0.0, 0.3, 1.0)
    return [(tuple(c * v for v in x), tuple(c * v for v in y), 1.0) for c in _TTEST_IND_SCALES]


def _ttest_ind_grid() -> list[tuple[tuple, tuple, float, float, float]]:
    every = [
        (*_ttest_ind_samples(n1, n2, 0.0, d, s), 1.0)
        for n1, n2 in _TTEST_IND_SIZES
        for d, s in _TTEST_IND_SHAPES
    ]
    two_sided = [*_ttest_ind_long(), *_ttest_ind_scaled()]
    two_sided += [(x, y, 1.0) for x, y in _TTEST_IND_EXACT]
    points = [(*p, e, alt) for p in every for e in (1.0, 0.0) for alt in _TTEST_ALTERNATIVES]
    return points + [(*p, e, 0.0) for p in two_sided for e in (1.0, 0.0)]


def _ttest_ind_constant_grid() -> list[tuple[tuple, tuple, float, float, float]]:
    return [(x, y, 1.0, e, 0.0) for x, y in _TTEST_IND_CONSTANT for e in (1.0, 0.0)]


def _ttest_ind_offset_grid() -> list[tuple[tuple, tuple, float, float, float]]:
    return [
        (*_ttest_ind_samples(n1, n2, loc, d, 1.0), 1.0, e, 0.0)
        for loc in _TTEST_IND_OFFSETS
        for n1, n2 in _TTEST_IND_SIZES[1:]
        for d in (0.3, 3.0)
        for e in (1.0, 0.0)
    ]


def _ttest_ind_tags(x: tuple, y: tuple, *_: float) -> list[str]:
    return [POLE] if len(set(x) | set(y)) == 1 else []


def _ttest_ind_parts(x: list, y: list, repeats: float, equal_var: float):
    """(difference of the means, its variance estimate, degrees of freedom), exactly: Student's
    pooled variance with n1 + n2 - 2 degrees of freedom, or Welch's v1 / n1 + v2 / n2 with
    Satterthwaite's (Welch 1947, Biometrika 34, 28-35)."""
    k = int(repeats)
    means, sums, sizes = [], [], []
    for sample in (x, y):
        v = [Fraction(float(a)) for a in sample]
        means.append(sum(v) / len(v))
        sums.append(k * sum((a - means[-1]) ** 2 for a in v))
        sizes.append(k * len(v))
    (s1, s2), (n1, n2) = sums, sizes
    if equal_var != 0:
        df = Fraction(n1 + n2 - 2)
        var = (s1 + s2) / df * (Fraction(1, n1) + Fraction(1, n2))
    else:
        a, b = s1 / (n1 - 1) / n1, s2 / (n2 - 1) / n2
        var, df = a + b, (a + b) ** 2 / (a * a / (n1 - 1) + b * b / (n2 - 1))
    return means[0] - means[1], var, df


def _mp_ttest_ind(
    x: list, y: list, repeats: mpmath.mpf, equal_var: mpmath.mpf, alternative: mpmath.mpf
):
    """(t, degrees of freedom, p-value) with t = (mean x - mean y) / sqrt(variance)."""
    diff, var, df = _ttest_ind_parts(x, y, repeats, equal_var)
    t = mpmath.sqrt(_mp_fraction(diff * diff / var)) * (1 if diff >= 0 else -1)
    df = _mp_fraction(df)
    if alternative == 0:
        return t, df, 2 * _mp_t_sf(df, abs(t))
    return t, df, _mp_t_sf(df, t if alternative > 0 else -t)


def _ttest_ind_condition(x: tuple, y: tuple) -> Fraction:
    """The relative condition number of mean x - mean y in the deviations from a common point
    near the data (their overall mean), which a double subtraction forms to a relative 2^-53
    each: (mean |x - m| + mean |y - m|) / |mean x - mean y|."""
    xs, ys = [Fraction(v) for v in x], [Fraction(v) for v in y]
    m = Fraction(float((sum(xs) + sum(ys)) / (len(xs) + len(ys))))
    diff = sum(xs) / len(xs) - sum(ys) / len(ys)
    size = sum(abs(v - m) for v in xs) / len(xs) + sum(abs(v - m) for v in ys) / len(ys)
    return size / abs(diff)


def ttest_ind_rounding_bounds(
    x: tuple, y: tuple, repeats: float, equal_var: float, alternative: float
) -> tuple[float, float]:
    """What a careful double-precision method may lose in t and in the p-value.

    The inputs are exact, so the deviations from a common point near the data are good to
    2^-53 each, however far the data lie from 0. With kappa the condition number of the difference of
    the means in them (_ttest_ind_condition), t is off by up to about (kappa + m + 8) 2^-53
    for patterns of m values in all: 2^-53 per deviation and per term of a sum (compensated or
    pairwise, so not growing with the repeats), and 8 more operations. The p-value adds
    |t f(t) / P| times that and, for Welch's test, |d log P / d log df| times the 8 + m of
    the degrees of freedom. 0 for t = 0 (whole numbers, every operation exact)."""
    diff, _, _ = _ttest_ind_parts(x, y, repeats, equal_var)
    if diff == 0:
        return 0.0, 0.0
    t, df, _ = _mp_ttest_ind(x, y, repeats, equal_var, alternative)
    ops = len(x) + len(y) + 8
    kappa = _mp_fraction(_ttest_ind_condition(x, y)) + ops
    sign = 1 if alternative > 0 else -1
    tail_at = abs(t) if alternative == 0 else sign * t
    tail = _mp_t_sf(df, tail_at)
    in_t = abs(t) * _mp_t_pdf(df, t) / tail
    in_df = mpmath.mpf(0)
    if equal_var == 0:
        h = df * mpmath.mpf(10) ** -8
        slope = _mp_t_sf(df + h, tail_at) - _mp_t_sf(df - h, tail_at)
        in_df = abs(slope / (2 * h) * df / tail)
    return float(kappa) * 2.0**-53, float(max(in_t, 1) * kappa + in_df * ops) * 2.0**-53


def _sc_ttest_ind_result(x: list, y: list, repeats: float, equal_var: float, alternative: float):
    k = int(repeats)
    return st.ttest_ind(
        np.tile(x, k),
        np.tile(y, k),
        equal_var=equal_var != 0,
        alternative=_TTEST_ALTERNATIVES[alternative],
    )


def _sc_ttest_ind(*args) -> tuple[float, float, float]:
    r = _sc_ttest_ind_result(*args)
    return float(r.statistic), float(r.df), float(r.pvalue)


def _ttest_ind_ci_grid() -> list[tuple[tuple, tuple, float, float, float]]:
    samples = [
        (*_ttest_ind_samples(n1, n2, 0.0, d, s), 1.0)
        for n1, n2 in _TTEST_IND_SIZES
        for d, s in _TTEST_IND_SHAPES[1:]
    ]
    points = [(*p, e, level) for p in samples for e in (1.0, 0.0) for level in (0.95, 0.999)]
    return points + [(*p, e, 0.95) for p in _ttest_ind_long() for e in (1.0, 0.0)]


def _mp_ttest_ind_ci(
    x: list, y: list, repeats: mpmath.mpf, equal_var: mpmath.mpf, level: mpmath.mpf
):
    """mean x - mean y -+ q sqrt(variance), q the t quantile at (1 + level) / 2."""
    diff, var, df = _ttest_ind_parts(x, y, repeats, equal_var)
    q = -_mp_t_ppf(_mp_fraction(df), (1 - level) / 2)
    margin = q * mpmath.sqrt(_mp_fraction(var))
    return _mp_fraction(diff) - margin, _mp_fraction(diff) + margin


def ttest_ind_ci_rounding_bound(
    x: tuple, y: tuple, repeats: float, equal_var: float, level: float
) -> float:
    """What a careful method may lose in the worse of the two limits: the difference of the
    means costs (kappa + m) 2^-53 (ttest_ind_rounding_bounds), the margin (m + 8) 2^-53 plus
    |d log q / d log p| 2^-53 for a tail p rounded once and |d log q / d log df| (m + 8) 2^-53 for
    Welch's degrees of freedom, relative to the smaller limit."""
    diff, _, df = _ttest_ind_parts(x, y, repeats, equal_var)
    low, high = _mp_ttest_ind_ci(x, y, repeats, equal_var, mpmath.mpf(level))
    df, d = _mp_fraction(df), abs(_mp_fraction(diff))
    p = (1 - mpmath.mpf(level)) / 2
    q = -_mp_t_ppf(df, p)
    ops = len(x) + len(y) + 8
    in_p = p / (q * _mp_t_pdf(df, q))
    in_df = mpmath.mpf(0)
    if equal_var == 0:
        # At a fixed tail p, dq / d df = -(d sf / d df) / (d sf / d q).
        h = df * mpmath.mpf(10) ** -8
        slope = (_mp_t_sf(df + h, q) - _mp_t_sf(df - h, q)) / (2 * h)
        in_df = abs(slope * df / (q * _mp_t_pdf(df, q)))
    kappa = _mp_fraction(_ttest_ind_condition(x, y))
    size = d * (kappa + ops) + (high - low) / 2 * (ops + in_p + in_df * ops)
    return float(size / min(abs(low), abs(high))) * 2.0**-53


def _sc_ttest_ind_ci(x: list, y: list, repeats: float, equal_var: float, level: float):
    ci = _sc_ttest_ind_result(x, y, repeats, equal_var, 0.0).confidence_interval(level)
    return float(ci.low), float(ci.high)


# Paired differences d_i. Untied: d_i = v_i - 500 + s with v_i = (7919 i) mod 1000 and s a
# whole number plus 1/4, so no two |d_i| agree and none is 0. Tied: v_i rounded down to a multiple
# of 200, less 500, plus s: s = 0 and 200 give no zeros, 100 and 300 do.
_WILCOXON_N = (5, 10, 25, 50)
_WILCOXON_SHIFTS = (0.25, 150.25, 600.25, -250.75)
_WILCOXON_TIED_N = (6, 12, 30)
_WILCOXON_TIED_SHIFTS = (0.0, 200.0, 100.0, 300.0)
_WILCOXON_SCALES = (1e-300, 1e-20, 1e200)
# W+ = W-, where the continuity correction must not move z past 0.
_WILCOXON_CENTRE = (1.0, 2.0, -3.0)
_WILCOXON_METHODS = {1.0: "exact", 2.0: "asymptotic", 3.0: "asymptotic"}
_WILCOXON_ZERO_METHODS = {0.0: "wilcox", 1.0: "pratt"}


def _wilcoxon_sample(n: int, shift: float, tied: bool) -> tuple[float, ...]:
    v = [(7919 * i) % 1000 for i in range(n)]
    return tuple((200 * (w // 200) if tied else w) - 500 + shift for w in v)


def _wilcoxon_grid() -> list[tuple[tuple[float, ...], float, float, float]]:
    ten = _wilcoxon_sample(10, 150.25, False)
    samples = [
        (_wilcoxon_sample(n, s, False), 0.0, (1.0, 2.0, 3.0))
        for n in _WILCOXON_N
        for s in _WILCOXON_SHIFTS
    ]
    samples += [(_WILCOXON_CENTRE, 0.0, (1.0, 2.0, 3.0))]
    samples += [((*ten, 0.0, 0.0), zero, m) for zero, m in ((0.0, (1.0, 2.0)), (1.0, (2.0, 3.0)))]
    for n in _WILCOXON_TIED_N:
        for s in _WILCOXON_TIED_SHIFTS:
            d = _wilcoxon_sample(n, s, True)
            samples += [(d, zero, (2.0, 3.0)) for zero in ((0.0, 1.0) if 0 in d else (0.0,))]
    points = [
        (d, zero, method, alt)
        for d, zero, methods in samples
        for method in methods
        for alt in _TTEST_ALTERNATIVES
    ]
    points += [(tuple(c * v for v in ten), 0.0, 3.0, 0.0) for c in _WILCOXON_SCALES]
    return points + [((0.0, 0.0, 0.0), 0.0, method, 0.0) for method in (2.0, 3.0)]


def _wilcoxon_tags(d: tuple, _zero: float, method: float, _alternative: float) -> list[str]:
    # No differences left: the normal approximation is z = 0 / 0.
    return [POLE] if method != 1 and not any(d) else []


def _wilcoxon_ranks(d: list, zero: float) -> tuple[int, int, int, int, int]:
    """(2 W+, 2 W-, n, number of zeros ranked, sum(t^3 - t) over ties), whole numbers: the ranks of
    |d| without the zeros (Wilcoxon 1945), or with them and then without the zeros' ranks
    (Pratt 1959)."""
    v = [float(a) for a in d]
    if zero == 0:
        v = [a for a in v if a != 0]
    size = [abs(a) for a in v]
    ranks = _mwu_twice_ranks(size)
    plus = sum(r for r, a in zip(ranks, v, strict=True) if a > 0)
    minus = sum(r for r, a in zip(ranks, v, strict=True) if a < 0)
    return plus, minus, len(v), size.count(0.0), _mwu_tie_term([a for a in size if a != 0], [])


def _wilcoxon_null_counts(n: int) -> list[int]:
    """c[w] = number of the 2^n sign patterns with W+ = w (no ties): subset sums of 1..n."""
    c = [1]
    for r in range(1, n + 1):
        c = [(c[w] if w < len(c) else 0) + (c[w - r] if w >= r else 0) for w in range(len(c) + r)]
    return c


def _wilcoxon_z(ranks: tuple[int, ...], correction: bool, alternative: float) -> mpmath.mpf:
    """(W+ - mean) / sd with mean (n (n + 1) - z (z + 1)) / 4 and variance
    (n (n + 1) (2 n + 1) - z (z + 1) (2 z + 1) - ties / 2) / 24 for z ranked zeros (Cureton 1967;
    Lehmann 1975, section 3.2). The continuity correction moves W+ by 1/2 towards the mean
    (two-sided; not past it) or against the alternative (one-sided). Whole numbers until the
    square root."""
    twice_plus, _, n, zeros, ties = ranks
    mean4 = n * (n + 1) - zeros * (zeros + 1)
    var48 = 2 * (n * (n + 1) * (2 * n + 1) - zeros * (zeros + 1) * (2 * zeros + 1)) - ties
    top = 2 * twice_plus - mean4  # 4 (W+ - mean)
    if correction:
        top -= 2 * int(alternative) if alternative != 0 else 2 * ((top > 0) - (top < 0))
    return top * mpmath.sqrt(mpmath.mpf(3) / var48)


def _mp_wilcoxon(d: list, zero: mpmath.mpf, method: mpmath.mpf, alternative: mpmath.mpf):
    """(W+, min(W+, W-), p-value)."""
    ranks = _wilcoxon_ranks(d, zero)
    twice_plus, twice_minus, n = ranks[:3]
    if method == 1:
        c, w = _wilcoxon_null_counts(n), twice_plus // 2
        if twice_plus % 2 or ranks[4]:
            raise ValueError("exact signed-rank p-value with ties")
        less, greater = sum(c[: w + 1]), sum(c[w:])
        two = min(2 * min(less, greater), 2**n)
        count = two if alternative == 0 else greater if alternative > 0 else less
        p = mpmath.mpf(count) / 2**n
    else:
        p = _mp_norm_tail(_wilcoxon_z(ranks, method == 2, float(alternative)), float(alternative))
    half = mpmath.mpf(1) / 2
    return twice_plus * half, min(twice_plus, twice_minus) * half, p


def wilcoxon_rounding_bound(d: tuple, zero: float, method: float, alternative: float) -> float:
    """What a careful double-precision method may lose in the p-value: W+ and W- are exact.
    Normal approximation: z comes from whole numbers by 4 rounded operations, 4 more
    make the tail, so 8 max(kappa_p, 1) 2^-53 with kappa_p = |z phi(z) / P|. Exact: counts
    that are sums of positive numbers, at most n roundings deep, so (n + 2) 2^-53."""
    ranks = _wilcoxon_ranks(d, zero)
    if method == 1:
        return (ranks[2] + 2) * 2.0**-53
    z = _wilcoxon_z(ranks, method == 2, alternative)
    p = _mp_norm_tail(z, alternative) / (2 if alternative == 0 else 1)
    return float(8 * max(abs(z) * mpmath.npdf(z) / p, 1)) * 2.0**-53


def _sc_wilcoxon(d: list, zero: float, method: float, alternative: float):
    def run(alt: str):
        return st.wilcoxon(
            d,
            zero_method=_WILCOXON_ZERO_METHODS[zero],
            correction=method == 2,
            alternative=alt,
            method=_WILCOXON_METHODS[method],
        )

    # SciPy's statistic is W+ for the one-sided tests and min(W+, W-) for the two-sided one.
    p = run(_TTEST_ALTERNATIVES[alternative]).pvalue
    return float(run("greater").statistic), float(run("two-sided").statistic), float(p)


_CONTINGENCY_TOLERANCE = (
    "For both numbers. The counts are whole numbers, so |O - E| N = |O N - R C| is one too and "
    "nothing cancels in a careful method, which is off by up to about (k + 4) 2^-53 for k cells; "
    "the p-value adds kappa_p = |x f(x) / Q|, about half the statistic in the tail "
    "(contingency_rounding_bound). "
)
_CONTINGENCY_DESCRIPTION = (
    "Chi-squared test of independence on a contingency table of counts (row by row, with the number of "
    "columns): Pearson's statistic sum (|O - E| - Y)^2 / E with E = row sum x column sum / total and "
    "its chi-squared p-value with (rows - 1)(columns - 1) degrees of freedom; correction 1 applies "
    "Yates' Y = min(1/2, |O - E|) where there is 1 degree of freedom, else Y = 0"
)

CHI2_CONTINGENCY = Spec(
    name="chi2_contingency",
    description=_CONTINGENCY_DESCRIPTION,
    inputs=("table", "columns", "correction"),
    outputs=("statistic", "pvalue"),
    tolerance=5e-13,
    tolerance_reason=(
        _CONTINGENCY_TOLERANCE + "The largest bound max(kappa_p, 1) (k + 4) 2^-53 on this grid is "
        "2.1e-13 (10 x 3 cells, statistic 126, p 3.4e-18); 5e-13 is the smallest round value above "
        "it, and above what forming O - E in doubles costs here (tested). SciPy's worst error is "
        "3.2e-13, at that point"
    ),
    grid_description=(
        "tables of 2 x 2, 2 x 3, 3 x 3, 4 x 5 and 10 x 3 counts round(b (1 + delta z_i)) with "
        "z_i = ((7919 i) mod 1000 - 500) / 1000 and (b, delta) = (10, 0.5), (10, 1.5), (1000, "
        "0.05), (1000, 0.3), (1e5, 0.01), (1e5, 0.03), the 2 x 2 ones without and with the "
        "correction, two of the 2 x 3 ones also with it (it must change nothing); nine small 2 x 2 "
        "tables without and with it, six of them with |O - E| < 1/2; two tables with proportional rows "
        "(statistic 0, p-value 1); and tables with a row or column of zeros, where E = 0 (0 / 0, "
        "tagged pole)"
    ),
    grid=_contingency_grid,
    mpmath_fn=_mp_chi2_contingency,
    scipy_name="scipy.stats.chi2_contingency",
    scipy_fn=_sc_chi2_contingency,
    input_tags=_contingency_tags,
)

CHI2_CONTINGENCY_NEAR = Spec(
    name="chi2_contingency_near",
    description=_CONTINGENCY_DESCRIPTION + "; large 2 x 2 tables that are nearly independent",
    inputs=("table", "columns", "correction"),
    outputs=("statistic", "pvalue"),
    tolerance=1e-13,
    tolerance_reason=(
        _CONTINGENCY_TOLERANCE + "The bound is 8.9e-16 at every point; 1e-13 is the usual "
        "tolerance (tested, also with a whole-number evaluation). A method that rounds E first loses "
        "about 2^-53 E / |O - E|. A dataset of its own, so that this loss is seen apart from "
        "chi2_contingency's results. SciPy is such a method and fails 10 points, by up to 1.1e-10"
    ),
    grid_description=(
        "two groups of m + 1 and m + 7 with a and round(a (m + 7) / (m + 1)) + k successes for (m, a, k) = "
        "(1e6, 1e5, 100), (1e6, 1e5, 10), (1e6, 5e5, 1), (1e6, 3, 1), (1e8, 1e7, 1000), (1e8, 1e7, "
        "10), (1e8, 5e7, 1), (1e9, 1e8, 100), each without and with the correction"
    ),
    grid=_contingency_near_grid,
    mpmath_fn=_mp_chi2_contingency,
    scipy_name="scipy.stats.chi2_contingency",
    scipy_fn=_sc_chi2_contingency,
)

_TTEST_IND_DESCRIPTION = (
    "Two-sample t-test of x against y, each sample repeated `repeats` times: statistic "
    "t = (mean x - mean y) / standard error, degrees of freedom and p-value; equal_var 1 Student's "
    "test (pooled variance), 0 Welch's; alternative -1 less, 0 two-sided, 1 greater"
)

TTEST_IND = Spec(
    name="ttest_ind",
    description=_TTEST_IND_DESCRIPTION,
    inputs=("x", "y", "repeats", "equal_var", "alternative"),
    outputs=("statistic", "df", "pvalue"),
    tolerance=1e-12,
    tolerance_reason=(
        "For every output, by the rule of ttest_1samp with the condition numbers in the deviations "
        "from a common point near the data, as for linregress (the inputs are exact, so distance "
        "from 0 costs nothing that double precision forces). A careful method is off by up to about "
        "(kappa + m + 8) 2^-53 in t, kappa being the condition number of mean x - mean y and m the "
        "number of values in the two patterns, and the p-value by |t f(t) / P| times that plus the "
        "error of Welch's degrees of freedom (ttest_ind_rounding_bounds). The largest bounds on "
        "this grid are 1.8e-14 for t and 9.4e-13 for the p-value (n = 30 and 30, d = 3, Welch: "
        "P = 3.6e-43); 1e-12 is the smallest round value above both (tested, also with a plain "
        "double evaluation). SciPy is off at 10 points: the samples times 1e-160, 1e-200, "
        "1e160 and 1e200, whose squares underflow or overflow, and Welch's test also at 1e-90 "
        "and 1e90, whose fourth powers do; its worst error elsewhere is 2.0e-14"
    ),
    grid_description=(
        "x_i = u_i, y_i = d + s w_i with u_i = ((7919 i) mod 1000 - 500) / 1000 and w_i = ((5601 i "
        "+ 17) mod 997 - 498) / 1000: sizes (2, 3), (5, 8), (30, 10), (30, 30) with (d, s) = (0.01, "
        "1), (0.3, 1), (0.3, 10), (3, 1), every alternative; two-sided only: sizes (10, 15), s = 1, "
        "repeated 20 times with d = 0.003 and 0.1, 200 times with 0.003 and 0.03, 2000 times with "
        "0.05; the sizes (5, 8), d = 0.3 samples times 1e-9, 1e-70, 1e-90, 1e-160, 1e-200, 1e70, 1e90, 1e160, "
        "1e200; whole numbers with equal means (t = 0, p = 1); and one constant sample; "
        "each with equal_var 1 and 0"
    ),
    grid=_ttest_ind_grid,
    mpmath_fn=_mp_ttest_ind,
    scipy_name="scipy.stats.ttest_ind",
    scipy_fn=_sc_ttest_ind,
)

TTEST_IND_OFFSET = Spec(
    name="ttest_ind_offset",
    description=_TTEST_IND_DESCRIPTION + "; samples far from 0 compared with their spread",
    inputs=("x", "y", "repeats", "equal_var", "alternative"),
    outputs=("statistic", "df", "pvalue"),
    tolerance=1e-12,
    tolerance_reason=(
        "As for ttest_ind; the largest bounds are 7.8e-15 for t and 9.4e-13 for the p-value (tested, "
        "also with a plain double evaluation). A method that subtracts two rounded means loses about "
        "2^-53 |mean| / |mean x - mean y|. A dataset of its own, so that this loss is seen apart from "
        "ttest_ind's results, as skew_offset is (docs/status.md, question 7). SciPy is such a method and fails "
        "22 points, by up to 5.6e-7"
    ),
    grid_description=(
        "loc + the ttest_ind samples for loc in {1e4, 1e8}, sizes (5, 8), (30, 10), (30, 30), d in "
        "{0.3, 3}, s = 1, two-sided, each with equal_var 1 and 0"
    ),
    grid=_ttest_ind_offset_grid,
    mpmath_fn=_mp_ttest_ind,
    scipy_name="scipy.stats.ttest_ind",
    scipy_fn=_sc_ttest_ind,
)

TTEST_IND_CONSTANT = Spec(
    name="ttest_ind_constant",
    description=_TTEST_IND_DESCRIPTION + "; two constant and equal samples",
    inputs=("x", "y", "repeats", "equal_var", "alternative"),
    outputs=("statistic", "pvalue"),
    tolerance=1e-12,
    tolerance_reason=(
        "As for ttest_ind, though every point is undefined: t is 0 / 0. A dataset of its own, "
        "without the degrees of freedom, because Student's n1 + n2 - 2 are defined there while a tag "
        "covers the whole point. SciPy gives NaN for the samples of 2, but t = 0, 1.41 and 1.69 for "
        "those of 0.1, whose rounded means differ from 0.1"
    ),
    grid_description=(
        "2 five times against 2 four times, 0.1 three times against 0.1 three times and four times "
        "(tagged pole), two-sided, each with equal_var 1 and 0"
    ),
    grid=_ttest_ind_constant_grid,
    mpmath_fn=lambda *args: _mp_ttest_ind(*args)[::2],
    scipy_name="scipy.stats.ttest_ind",
    scipy_fn=lambda *args: _sc_ttest_ind(*args)[::2],
    input_tags=_ttest_ind_tags,
)

TTEST_IND_CI = Spec(
    name="ttest_ind_ci",
    description=(
        "Two-sided confidence interval for mean x - mean y at the given level, from the two-sample "
        "t-test of ttest_ind: mean x - mean y -+ q x standard error with q Student's t quantile at "
        "(1 + level) / 2"
    ),
    inputs=("x", "y", "repeats", "equal_var", "level"),
    outputs=("low", "high"),
    tolerance=5e-13,
    tolerance_reason=(
        "For both limits. A careful method loses what ttest_ind allows in the difference of the means "
        "and the standard error, plus the quantile's share of the rounded tail and degrees of "
        "freedom; near a limit of 0 the difference and the margin cancel "
        "(ttest_ind_ci_rounding_bound). The largest bound on this grid is 3.1e-13 (n = 30 and 30, "
        "d = 0.3, level 0.999: upper limit -0.014); 5e-13 is the smallest round value above it "
        "(tested). SciPy's worst error is 2.1e-13, at that point"
    ),
    grid_description=(
        "the ttest_ind samples of sizes (2, 3), (5, 8), (30, 10), (30, 30) with (d, s) = (0.3, 1), "
        "(0.3, 10), (3, 1) at levels 0.95 and 0.999, and the repeated ones at 0.95, each with "
        "equal_var 1 and 0"
    ),
    grid=_ttest_ind_ci_grid,
    mpmath_fn=_mp_ttest_ind_ci,
    scipy_name="scipy.stats.ttest_ind(...).confidence_interval",
    scipy_fn=_sc_ttest_ind_ci,
)

WILCOXON = Spec(
    name="wilcoxon",
    description=(
        "Wilcoxon signed-rank test on the paired differences d: the sum W+ of the average ranks of "
        "|d| where d > 0, min(W+, W-), and the p-value; zero_method 0 leaves zeros out (wilcox), 1 "
        "ranks them and then leaves their ranks out (pratt); method 1 exact null distribution, 2 "
        "normal approximation with the tie correction and the continuity correction, 3 the same "
        "without the continuity correction; alternative -1 less, 0 two-sided, 1 greater. SciPy's "
        "statistic is min(W+, W-) for the two-sided test and W+ for the others, R's is W+"
    ),
    inputs=("d", "zero_method", "method", "alternative"),
    outputs=("w_plus", "w_min", "pvalue"),
    tolerance=1e-13,
    tolerance_reason=(
        "For every output, by the rule of ttest_1samp. The rank sums are half-integers, exact in double "
        "arithmetic; the exact p-value is a ratio of counts (at most n + 2 roundings deep), and the "
        "approximate one takes 8 rounded operations, times kappa_p = |z phi(z) / P| "
        "(wilcoxon_rounding_bound). The largest bound on this grid is 3.5e-14 (n = 50, all d > 0, z = "
        "6.2); 1e-13, the usual tolerance, is above it (tested, also with a plain double "
        "evaluation). SciPy's worst error is 5.2e-15"
    ),
    grid_description=(
        "d_i = v_i - 500 + s with v_i = (7919 i) mod 1000, i = 0..n-1: n in {5, 10, 25, 50}, s in {0.25, "
        "150.25, 600.25, -250.75} (no ties) and (1, 2, -3), where W+ = W-, methods 1 to 3; v_i "
        "rounded down to a multiple of 200, n in {6, 12, 30}, s in {0, 200} (ties) and {100, 300} "
        "(ties and zeros, both zero methods), methods 2 and 3; the n = 10, s = 150.25 sample with two "
        "zeros added, zero method 0 with methods 1 and 2, zero method 1 with 2 and 3; each with every "
        "alternative; two-sided only: that sample times 1e-300, 1e-20, 1e200, method 3; and (0, 0, 0), "
        "methods 2 and 3, where z is 0 / 0 (tagged pole)"
    ),
    grid=_wilcoxon_grid,
    mpmath_fn=_mp_wilcoxon,
    scipy_name="scipy.stats.wilcoxon",
    scipy_fn=_sc_wilcoxon,
    input_tags=_wilcoxon_tags,
)


# --- betaincinv ----------------------------------------------------------------

# The betainc parameters; probabilities as for gamma_ppf, with fewer in the bulk.
_BETAINCINV_P = (0.0, 5e-324, 1e-300, 1e-100, 1e-20, 1e-10, 1e-5, 1e-3, 0.01, 0.1, 0.25, 0.5,
                 0.75, 0.9, 0.99, 0.999, 1 - 1e-5, 1 - 1e-10, 1 - 1e-15, 1.0)  # fmt: skip


def _betaincinv_grid() -> list[tuple[float, float, float]]:
    pairs = itertools.product(_BETAINC_AB, repeat=2)
    return [(a, b, p) for a, b in pairs for p in _BETAINCINV_P]


def _mp_betainc_tail(a: mpmath.mpf, b: mpmath.mpf, x: mpmath.mpf, y: mpmath.mpf, lower: bool):
    """I_x(a, b) (lower) or 1 - I_x(a, b) (upper), with y = 1 - x given separately.

    The continued fraction is evaluated on whichever side of the switch point
    (a+1)/(a+b+2) it converges, at x or at y = 1 - x, so neither tail forms
    1 minus a number near 1 and both keep full relative precision.
    """
    if x <= (a + 1) / (a + b + 2):
        direct = _mp_betainc_cf(a, b, x)
        return direct if lower else 1 - direct
    mirrored = _mp_betainc_cf(b, a, y)  # = 1 - I_x(a, b)
    return 1 - mirrored if lower else mirrored


def _mp_betaincinv(a: mpmath.mpf, b: mpmath.mpf, p: mpmath.mpf) -> mpmath.mpf:
    """The x with I_x(a, b) = p (0 <= p <= 1): x = 1 / (1 + e^-s) with s from
    _mp_betaincinv_logit; x = 0 at p = 0 and x = 1 at p = 1 (the ends of the support)."""
    if p == 0 or p == 1:
        return p
    s = _mp_betaincinv_logit(a, b, p)
    with mpmath.extradps(20):
        return 1 / (1 + mpmath.exp(-s))


def _mp_betaincinv_logit(a: mpmath.mpf, b: mpmath.mpf, p: mpmath.mpf) -> mpmath.mpf:
    """s = log(x / (1 - x)) for the x with I_x(a, b) = p (0 < p < 1), by
    Newton's method on a logarithm.

    In s = log(x / (1 - x)) both x = 1 / (1 + e^-s) and 1 - x = 1 / (1 + e^s)
    keep full relative precision, so quantiles near 0 and near 1 are equally
    accurate. For p <= 1/2 the root of log I = log p, for p > 1/2 the root of
    log(1 - I) = log(1 - p) (1 - p is exact for a double p at any working
    precision above 53 bits); both are smooth and monotone in s, with slope
    x^a (1-x)^b / (B(a, b) I) (respectively over 1 - I). Bracketing from the
    mean, bisection to within 1e-3 and then Newton's method, as for t_ppf
    and gamma_ppf.
    """
    lower = p <= mpmath.mpf(1) / 2
    q = p if lower else 1 - p
    sign = 1 if lower else -1
    eps = mpmath.mpf(10) ** (-mpmath.mp.dps - 5)
    with mpmath.extradps(20):
        log_q = mpmath.log(q)
        log_beta = mpmath.log(mpmath.beta(a, b))

        def tail(s: mpmath.mpf) -> mpmath.mpf:
            x, y = 1 / (1 + mpmath.exp(-s)), 1 / (1 + mpmath.exp(s))
            return x, y, _mp_betainc_tail(a, b, x, y, lower)

        def g(s: mpmath.mpf) -> mpmath.mpf:
            # Increasing in s for both branches after the sign.
            return sign * (mpmath.log(tail(s)[2]) - log_q)

        s0 = mpmath.log(a / b)  # the mean a / (a + b)
        lo = hi = s0
        with mpmath.workdps(_BRACKET_DPS):
            step = mpmath.mpf(1) / 1000
            while g(lo) > 0:
                lo -= step
                step *= 2
            step = mpmath.mpf(1) / 1000
            while g(hi) < 0:
                hi += step
                step *= 2
            while hi - lo > mpmath.mpf(1) / 1000:
                mid = (lo + hi) / 2
                if g(mid) > 0:
                    hi = mid
                else:
                    lo = mid
        s = (lo + hi) / 2
        for _ in range(100):
            x, y, t = tail(s)
            slope = mpmath.exp(a * mpmath.log(x) + b * mpmath.log(y) - log_beta) / t
            step = sign * (mpmath.log(t) - log_q) / slope
            s -= step
            if abs(step) <= eps:
                return s
    raise ArithmeticError(f"betaincinv({a}, {b}, {p}) did not converge")


BETAINCINV = Spec(
    name="betaincinv",
    description=(
        "Inverse of the regularized incomplete beta function: the x with I_x(a, b) = p "
        "(the beta distribution's quantile function)"
    ),
    inputs=("a", "b", "p"),
    tolerance=2e-13,
    tolerance_reason=(
        "a, b and p are exact doubles and 1 - p is exact for p >= 1/2, but in the lower tail the "
        "quantile is x = exp(L) with L = log(p a B(a, b)) / a approximately; rounding L (or 1/a, "
        "which multiplies it) to a double changes x by |L| times 2^-53. The largest |L| at a "
        "nonzero, normal quantile below 1 on this grid is 700.0 (a = 1, b = 1e4, p = 1e-300, "
        "x = 1e-304), so up to 7.8e-14 is unavoidable; near x = 1 the same holds for 1 - x, which "
        "moves x by less. 2e-13 allows 2.6x that and matches t_ppf and gamma_ppf. SciPy's worst "
        "error at the points it gets within tolerance is 2.0e-13 (a = 1000, b = 1e4, p = 0.75); "
        "it fails 105 points: NaN for 29 points with p <= 1e-300, about 2.2e-308 (just below the "
        "smallest normal double) where the quantile is smaller (41 points), errors from 1.2e-12 "
        "to 911x at 33 points with p <= 1e-300 (e.g. 0.375 instead of 0.477 at a = 1000, "
        "b = 0.5, p = 5e-324), and 2.8e-13 and 2.1e-13 at a = 1000, b = 1e4, p = 0.999 and "
        "1 - 1e-5"
    ),
    grid_description=(
        "a, b in {0.1, 0.5, 1, 2, 5, 10, 100, 1000, 10000} x p in {0, 5e-324, 1e-300, 1e-100, "
        "1e-20, 1e-10, 1e-5, 1e-3, 0.01, 0.1, 0.25, 0.5, 0.75, 0.9, 0.99, 0.999, and the doubles nearest 1 - 1e-5, "
        "1 - 1e-10, 1 - 1e-15, 1}; the quantile is 0 at p = 0 and 1 at p = 1 (the ends of the "
        "support, so not poles); for small a the lower-tail quantiles are below the smallest "
        "double, and for small b the upper-tail quantiles round to 1"
    ),
    grid=_betaincinv_grid,
    mpmath_fn=_mp_betaincinv,
    scipy_name="scipy.special.betaincinv",
    scipy_fn=sc.betaincinv,
)

# --- beta_cdf and beta_sf ----------------------------------------------------

# The betainc parameters; x across both tails, the bulk and the ends of the
# support, plus the mean + k standard deviations (narrow for large a and b).
_BETA_X = (0.0, 1e-300, 1e-100, 1e-20, 1e-10, 1e-5, 1e-3, 0.01, 0.1, 0.3, 0.5, 0.7, 0.9,
           0.99, 0.999, 1 - 1e-5, 1 - 1e-10, 1 - 1e-15, 1.0)  # fmt: skip
_BETA_K = (-10, -3, -1, 0, 1, 3, 10)


def _beta_x_grid() -> list[tuple[float, float, float]]:
    points = set()
    for a, b in itertools.product(_BETAINC_AB, repeat=2):
        points.update((a, b, x) for x in _BETA_X)
        mean = a / (a + b)
        sd = math.sqrt(a * b / ((a + b) ** 2 * (a + b + 1)))
        points.update((a, b, x) for k in _BETA_K if 0 < (x := mean + k * sd) < 1)
    return sorted(points)


def _mp_beta_cdf(a: mpmath.mpf, b: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    """I_x(a, b), the beta distribution's cdf at x (0 <= x <= 1).

    The continued fraction on whichever side of the switch point converges
    (_mp_betainc_tail), with y = 1 - x exact, so neither tail loses relative
    precision; 0 and 1 at the ends of the support. Tested against
    mpmath.betainc, the positive-term series and closed forms.
    """
    if x == 0 or x == 1:
        return x
    return _mp_betainc_tail(a, b, x, mpmath.fsub(1, x, exact=True), lower=True)


def _mp_beta_sf(a: mpmath.mpf, b: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    """1 - I_x(a, b), the survival function, with full relative precision in both tails."""
    if x == 0 or x == 1:
        return 1 - x
    return _mp_betainc_tail(a, b, x, mpmath.fsub(1, x, exact=True), lower=False)


def beta_prefix_log_magnitude(a: float, b: float, x: float) -> float:
    """The largest |log| among the factors of the prefix x^a (1-x)^b / B(a, b)
    when formed separately: a ln x, b ln(1 - x), ln Gamma(a), ln Gamma(b) and
    ln Gamma(a + b). Rounding each to a double loses this times 2^-53."""
    a, b, x = mpmath.mpf(a), mpmath.mpf(b), mpmath.mpf(x)
    y = mpmath.fsub(1, x, exact=True)
    terms = (a * mpmath.log(x), b * mpmath.log(y), mpmath.loggamma(a), mpmath.loggamma(b),
             mpmath.loggamma(a + b))  # fmt: skip
    return float(max(abs(t) for t in terms))


_BETA_GRID_DESCRIPTION = (
    "a, b in {0.1, 0.5, 1, 2, 5, 10, 100, 1000, 10000} x x in {0, 1e-300, 1e-100, 1e-20, "
    "1e-10, 1e-5, 1e-3, 0.01, 0.1, 0.3, 0.5, 0.7, 0.9, 0.99, 0.999, and the doubles nearest "
    "1 - 1e-5, 1 - 1e-10, 1 - 1e-15, 1}, plus x = a/(a+b) + k sd (rounded to a double) for "
    "k in {-10, -3, -1, 0, 1, 3, 10} where 0 < x < 1, sd the standard deviation of Beta(a, b)"
)

BETA_CDF = Spec(
    name="beta_cdf",
    description=(
        "Beta distribution cumulative distribution function I_x(a, b) on [0, 1], "
        "including both tails and the ends of the support"
    ),
    inputs=("a", "b", "x"),
    tolerance=5e-13,
    tolerance_reason=(
        "Same function as betainc, so betainc's tolerance, 5e-13 (tightened from 1e-12 by the "
        "owner on 2026-12-11, docs/tolerance-proposal.md). "
        "The prefix x^a (1-x)^b / B(a, b) of the smaller of I and 1 - I is a "
        "product of factors whose logarithms (a ln x, b ln(1 - x), ln Gamma(a), ln Gamma(b), "
        "ln Gamma(a + b)) reach 1.78e5 in magnitude at a normal result on this grid "
        "(ln Gamma(2e4) at a = b = 1e4); rounding each to a double separately loses up to "
        "1.78e5 * 2^-53 = 2.0e-11, while combining them before rounding (Boost's Lanczos-based "
        "prefix) does not, so 5e-13 demands the careful method; the patched puruspe in "
        "fixes/puruspe is within 1.1e-13 here. SciPy's worst error here is "
        "1.1e-13 (a = b = 1000, x = 0.3), except 1.1e-9 at a = b = 1/2, x = 1 - 1e-15, where "
        "the closed form (2/pi) asin(sqrt x) confirms mpmath. The ends of the support give 0 "
        "and 1 exactly"
    ),
    grid_description=_BETA_GRID_DESCRIPTION,
    grid=_beta_x_grid,
    mpmath_fn=_mp_beta_cdf,
    scipy_name="scipy.stats.beta.cdf",
    scipy_fn=lambda a, b, x: st.beta.cdf(x, a, b),
)

BETA_SF = Spec(
    name="beta_sf",
    description="Beta distribution survival function 1 - I_x(a, b) on [0, 1]",
    inputs=("a", "b", "x"),
    tolerance=5e-13,
    tolerance_reason=(
        "1 - I, with beta_cdf's tolerance for the same reasons (largest prefix logarithm "
        "1.78e5 at a = b = 1e4). Computed as the complement 1 - I only where I is not close to "
        "1, the upper tail keeps full relative precision, which this tolerance demands down to "
        "the smallest normal double. SciPy's worst error here is 1.0e-15, except at a = b = 1/2, "
        "x = 1e-20, where it returns 1 for 1 - (2/pi) 1e-10 (6.4e-11 off; the closed form "
        "confirms mpmath)"
    ),
    grid_description="the beta_cdf grid",
    grid=_beta_x_grid,
    mpmath_fn=_mp_beta_sf,
    scipy_name="scipy.stats.beta.sf",
    scipy_fn=lambda a, b, x: st.beta.sf(x, a, b),
)

# --- beta_pdf ----------------------------------------------------------------------

# Shapes on both sides of 80, where a method may switch from gamma functions to
# their logarithms, up to 1e10.
_BETA_PDF_AB = (0.1, 0.5, 1.0, 2.5, 10.0, 80.0, 100.0, 1e3, 1e5, 1e10)
_BETA_PDF_X = (0.0, 5e-324, 1e-300, 1e-20, 1e-5, 0.01, 0.1, 0.3, 0.5, 0.7, 0.9, 0.99, 1 - 1e-5,
               1 - 1e-15, 1.0)  # fmt: skip


def _beta_pdf_grid() -> list[tuple[float, float, float]]:
    points = set(itertools.product(_BETA_PDF_AB, _BETA_PDF_AB, _BETA_PDF_X))
    for a, b in itertools.product(_BETA_PDF_AB, repeat=2):
        mean = a / (a + b)
        sd = math.sqrt(a * b / ((a + b) ** 2 * (a + b + 1)))
        points.update((a, b, x) for k in _BETA_K if 0 < (x := mean + k * sd) < 1)
    return sorted(points)


def _beta_pdf_tags(a: float, b: float, x: float) -> list[str]:
    # The density is infinite at the end of the support where a shape is below 1.
    return [POLE] if (x == 0 and a < 1) or (x == 1 and b < 1) else []


def _mp_beta_pdf(a: mpmath.mpf, b: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    """x^(a - 1) (1 - x)^(b - 1) / B(a, b) (A&S 26.1.33), formed from its logarithm.

    1 - x is exact; the log-gamma terms reach 4.5e11 (a = b = 1e10) and 100 extra bits keep
    far more than the working precision. At an end of the support that is not a
    pole the density is b (x = 0, a = 1), a (x = 1, b = 1) or 0.
    """
    if x == 0:
        return b if a == 1 else mpmath.mpf(0)
    if x == 1:
        return a if b == 1 else mpmath.mpf(0)
    y = mpmath.fsub(1, x, exact=True)
    with mpmath.extraprec(100):
        log_b = mpmath.loggamma(a) + mpmath.loggamma(b) - mpmath.loggamma(a + b)
        return mpmath.exp((a - 1) * mpmath.log(x) + (b - 1) * mpmath.log(y) - log_b)


def _sc_beta_pdf(a: float, b: float, x: float) -> float:
    """SciPy's beta.pdf, recorded as NaN where it raises OverflowError (Boost's
    ibeta_derivative at x = 5e-324 with a < 1, where the density is a finite
    double)."""
    try:
        return st.beta.pdf(x, a, b)
    except OverflowError:
        return math.nan


BETA_PDF = Spec(
    name="beta_pdf",
    description="Beta distribution density x^(a - 1) (1 - x)^(b - 1) / B(a, b) on [0, 1]",
    inputs=("a", "b", "x"),
    tolerance=2e-13,
    tolerance_reason=(
        "a, b and x are exact. For a, b > 1 the density is a + b - 1 times the binomial "
        "probability of k = a - 1 in n = a + b - 2 trials, so the reasoning of binom_pmf "
        "applies: Loader's saddle-point form (with log1p(-x) for 1 - x) gives log f to within a "
        "few ulps of itself, and exponentiating it costs about |log f| 2^-53, at most 7.9e-14 "
        "at a normal result (|log f| <= 709.8; tested). 2e-13 as for binom_pmf. Subtracting "
        "log-gamma values loses about their size (4.5e11 for ln Gamma(2e10)) times 2^-53. "
        "Results below 2.2e-308 are judged relative to that number (conventions)"
    ),
    grid_description=(
        "a, b in {0.1, 0.5, 1, 2.5, 10, 80, 100, 1e3, 1e5, 1e10} x x in {0, 5e-324, 1e-300, 1e-20, "
        "1e-5, 0.01, 0.1, 0.3, 0.5, 0.7, 0.9, 0.99, and the doubles nearest 1 - 1e-5, 1 - 1e-15, 1}, "
        "plus x = a/(a+b) + k sd (rounded to a double) for k in {-10, -3, -1, 0, 1, 3, 10} where "
        "0 < x < 1, sd the standard deviation of Beta(a, b); x = 0 with a < 1 and x = 1 with "
        "b < 1 are tagged pole (infinite density)"
    ),
    grid=_beta_pdf_grid,
    mpmath_fn=_mp_beta_pdf,
    scipy_name="scipy.stats.beta.pdf (NaN where it raises OverflowError)",
    scipy_fn=_sc_beta_pdf,
    input_tags=_beta_pdf_tags,
)

# --- F distribution (Fisher-Snedecor) -----------------------------------------

# Degrees of freedom d1, d2 (every pair): heavy tails (0.5, 1, 2), small and
# moderate integers, and large values where F concentrates near 1. With
# a = d1/2, b = d2/2 these are shapes the beta grid does not have.
_F_DF = (0.5, 1.0, 2.0, 5.0, 10.0, 30.0, 100.0, 1000.0, 1e5)
_F_X = (0.0, 1e-300, 1e-100, 1e-20, 1e-10, 1e-5, 1e-3, 0.01, 0.1, 0.5, 1.0, 2.0, 5.0, 10.0,
        100.0, 1e3, 1e5, 1e10, 1e20, 1e100, 1e300)  # fmt: skip
_F_K = (-10, -3, -1, 1, 3, 10)


def _f_x_grid() -> list[tuple[float, float, float]]:
    points = set()
    for d1, d2 in itertools.product(_F_DF, repeat=2):
        points.update((d1, d2, x) for x in _F_X)
        # Around 1 in steps of about the standard deviation of log F.
        sd = math.sqrt(2 / d1 + 2 / d2)
        points.update((d1, d2, x) for k in _F_K if (x := 1 + k * sd) > 0)
    return sorted(points)


def _mp_f_beta_args(d1: mpmath.mpf, d2: mpmath.mpf, x: mpmath.mpf):
    """a = d1/2, b = d2/2, z = d1 x / (d1 x + d2) and y = 1 - z = d2 / (d1 x + d2):
    F(x; d1, d2) = I_z(a, b) (A&S 26.6.2, DLMF 8.17 with the substitution
    z = d1 x / (d1 x + d2)). z and y are formed separately, so neither loses
    relative precision when the other is close to 1."""
    t = d1 * x
    return d1 / 2, d2 / 2, t / (t + d2), d2 / (t + d2)


def _mp_f_cdf(d1: mpmath.mpf, d2: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    """F(x; d1, d2) for x >= 0, with full relative precision in both tails."""
    if x == 0:
        return mpmath.mpf(0)
    return _mp_betainc_tail(*_mp_f_beta_args(d1, d2, x), lower=True)


def _mp_f_sf(d1: mpmath.mpf, d2: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    """1 - F(x; d1, d2) for x >= 0, with full relative precision in both tails."""
    if x == 0:
        return mpmath.mpf(1)
    return _mp_betainc_tail(*_mp_f_beta_args(d1, d2, x), lower=False)


def f_condition(d1: float, d2: float, x: float, upper: bool) -> mpmath.mpf:
    """|x f(x) / F(x)| (upper: over 1 - F(x)): the relative change of F per
    relative change of x, z or y. x f(x) = z^a y^b / B(a, b), so it is also the
    beta prefix over the tail."""
    d1, d2, x = mpmath.mpf(d1), mpmath.mpf(d2), mpmath.mpf(x)
    a, b, z, y = _mp_f_beta_args(d1, d2, x)
    prefix = mpmath.exp(a * mpmath.log(z) + b * mpmath.log(y) - mpmath.log(mpmath.beta(a, b)))
    tail = _mp_f_sf(d1, d2, x) if upper else _mp_f_cdf(d1, d2, x)
    return prefix / tail


def _f_ppf_grid() -> list[tuple[float, float, float]]:
    pairs = itertools.product(_F_DF, repeat=2)
    return [(d1, d2, p) for d1, d2 in pairs for p in _BETAINCINV_P]


def _f_ppf_tags(d1: float, d2: float, p: float) -> list[str]:
    # The quantile is +inf at p = 1; at p = 0 it is 0, the end of the support.
    return [POLE] if p == 1.0 else []


def _mp_f_ppf(d1: mpmath.mpf, d2: mpmath.mpf, p: mpmath.mpf) -> mpmath.mpf:
    """The x with F(x; d1, d2) = p (0 <= p < 1).

    With z = I^-1_p(d1/2, d2/2), x = (d2 / d1) z / (1 - z) = (d2 / d1) e^s for
    s = log(z / (1 - z)) from _mp_betaincinv_logit, so neither z nor 1 - z is
    rounded on the way and quantiles in both tails keep full relative precision.
    """
    if p == 0:
        return mpmath.mpf(0)
    s = _mp_betaincinv_logit(d1 / 2, d2 / 2, p)
    with mpmath.extradps(20):
        return d2 / d1 * mpmath.exp(s)


_F_DF_DESCRIPTION = "d1, d2 in {0.5, 1, 2, 5, 10, 30, 100, 1000, 1e5} (every pair)"

F_CDF = Spec(
    name="f_cdf",
    description=(
        "F (Fisher-Snedecor) distribution cumulative distribution function F(x; d1, d2) "
        "= I_z(d1/2, d2/2) with z = d1 x / (d1 x + d2)"
    ),
    inputs=("d1", "d2", "x"),
    tolerance=1e-12,
    tolerance_reason=(
        "Same function as betainc (F(x) = I_z(d1/2, d2/2)), so betainc's tolerance as it stood "
        "before 2026-12-11, 1e-12 (accepted by the owner). It stays at 1e-12 when betainc goes "
        "to 5e-13 (docs/tolerance-proposal.md, part 65), because the input rounding below alone "
        "can cost more than 5e-13: forming z takes three roundings (d1 x, the sum, the "
        "quotient), up to about 5.4e-13 at the worst-conditioned point, before the incomplete "
        "beta function's own error; and SciPy needs 9.9e-13. Two error sources: (1) forming "
        "z = d1 x / (d1 x + d2) or y = 1 - z = d2 / (d1 x + d2) directly costs a few roundings, "
        "which change F by the condition number |x f(x) / F(x)| (= z^a y^b / (B(a, b) F)) times "
        "2^-53 each; its largest value at a normal result on this grid is 1648 (d1 = d2 = 1e5, "
        "x = 0.937), so about 1.8e-13 per rounding. Forming y as 1 - z instead loses "
        "2^-53 z / y relative to y, unbounded as x grows, and is not needed. (2) The prefix "
        "z^a y^b / B(a, b) has logarithms up to 1.05e6 (ln Gamma(1e5) at d1 = d2 = 1e5); rounding "
        "them separately costs up to 1.2e-10, combining them before rounding (Boost's "
        "Lanczos-based prefix) does not, so 1e-12 demands the careful method. SciPy's worst error "
        "at the points it gets within tolerance is 9.9e-13 (d1 = 1e5, d2 = 10, x = 0.553); it "
        "fails 6: 1.1e-12 to 1.7e-12 at d1 = 1e5 with d2 = 10 or 30 (it forms z near 1 and "
        "betainc rounds 1 - z), and 1 instead of 1 - 6.4e-11 at d1 = d2 = 1, x = 1e20 (the "
        "closed form (2/pi) atan(sqrt x) confirms mpmath). x = 0 gives 0 exactly"
    ),
    grid_description=(
        f"{_F_DF_DESCRIPTION} x x in {{0, 1e-300, 1e-100, 1e-20, 1e-10, 1e-5, 1e-3, 0.01, 0.1, "
        "0.5, 1, 2, 5, 10, 100, 1e3, 1e5, 1e10, 1e20, 1e100, 1e300}, plus x = 1 + k s (rounded "
        "to a double) for k in {-10, -3, -1, 1, 3, 10} where x > 0, s = sqrt(2/d1 + 2/d2) "
        "(about the standard deviation of log F)"
    ),
    grid=_f_x_grid,
    mpmath_fn=_mp_f_cdf,
    scipy_name="scipy.stats.f.cdf",
    scipy_fn=lambda d1, d2, x: st.f.cdf(x, d1, d2),
)

F_SF = Spec(
    name="f_sf",
    description="F (Fisher-Snedecor) distribution survival function 1 - F(x; d1, d2)",
    inputs=("d1", "d2", "x"),
    tolerance=1e-12,
    tolerance_reason=(
        "1 - F, with f_cdf's tolerance (kept at 1e-12 when betainc went to 5e-13) for the same "
        "reasons: the condition number |x f / (1 - F)| "
        "reaches 1549 at a normal result (d1 = d2 = 1e5, x = 1.063), about 1.7e-13 per rounding "
        "of z or y, and the prefix logarithms reach 1.05e6, so separately rounded logarithms can "
        "cost 1.2e-10. Computed from y = d2 / (d1 x + d2) directly, the upper tail keeps full "
        "relative precision for every x, which this tolerance demands down to the smallest "
        "normal double. SciPy's worst error at the points it gets within tolerance is 8.6e-13 "
        "(d1 = 30, d2 = 1e5, x = 5); it fails 11: 1.0e-12 to 2.4e-12 at d2 = 1e5 with d1 = 10 or "
        "30, and 1 instead of 1 - 6.4e-11 at d1 = d2 = 1, x = 1e-20 (the closed form confirms "
        "mpmath)"
    ),
    grid_description="the f_cdf grid",
    grid=_f_x_grid,
    mpmath_fn=_mp_f_sf,
    scipy_name="scipy.stats.f.sf",
    scipy_fn=lambda d1, d2, x: st.f.sf(x, d1, d2),
)

F_PPF = Spec(
    name="f_ppf",
    description="F (Fisher-Snedecor) distribution quantile function F^-1(p; d1, d2)",
    inputs=("d1", "d2", "p"),
    tolerance=2e-13,
    tolerance_reason=(
        "d1, d2 and p are exact doubles and 1 - p is exact for p >= 1/2, but in the tails the "
        "quantile is x = exp(L) with L of the order of log(p) / a (lower tail) or "
        "-log(1 - p) / b (upper tail); rounding L (or 1/a, 1/b, d2/d1, which multiply it) to a "
        "double changes x by |L| times 2^-53. The largest |L| at a positive, normal quantile on "
        "this grid is 690.8 (d1 = 2, p = 1e-300, x = 1e-300), so up to 7.7e-14 is unavoidable; "
        "2e-13 allows 2.6x that and matches betaincinv. SciPy's worst error at the points it "
        "gets within tolerance is 1.8e-13 (d1 = d2 = 1000, p = 1e-100); it fails 101 points, "
        "all with p <= 1e-100: NaN at 27 points, numbers from 1.1e-308 to 4.5e-303 "
        "where the quantile is 0 or subnormal (41 points), and errors from 8.5e-12 to 911x at "
        "33 points (e.g. 3e-5 instead of 6.7e-4 at d1 = 1e5, d2 = 1, p = 5e-324)"
    ),
    grid_description=(
        f"{_F_DF_DESCRIPTION} x p in {{0, 5e-324, 1e-300, 1e-100, 1e-20, 1e-10, 1e-5, 1e-3, "
        "0.01, 0.1, 0.25, 0.5, 0.75, 0.9, 0.99, 0.999, and the doubles nearest 1 - 1e-5, "
        "1 - 1e-10, 1 - 1e-15, 1}; the quantile is 0 at p = 0 (the end of the support) and "
        "p = 1 is tagged pole (+inf); quantiles beyond the largest double are tagged overflow"
    ),
    grid=_f_ppf_grid,
    mpmath_fn=_mp_f_ppf,
    scipy_name="scipy.stats.f.ppf",
    scipy_fn=lambda d1, d2, p: st.f.ppf(p, d1, d2),
    input_tags=_f_ppf_tags,
)

# --- beta_isf and f_isf --------------------------------------------------------

_BETA_ISF_AB = (0.1, 0.5, 1.0, 2.0, 10.0, 100.0, 1e5)
_F_ISF_DF = (0.5, 1.0, 2.0, 5.0, 30.0, 1000.0, 1e5)


def _beta_isf_grid() -> list[tuple[float, float, float]]:
    return list(itertools.product(_BETA_ISF_AB, _BETA_ISF_AB, _ISF_Q))


def _f_isf_grid() -> list[tuple[float, float, float]]:
    return list(itertools.product(_F_ISF_DF, _F_ISF_DF, _ISF_Q))


def _mp_beta_isf(a: mpmath.mpf, b: mpmath.mpf, q: mpmath.mpf) -> mpmath.mpf:
    """The x with 1 - I_x(a, b) = q (0 <= q <= 1).

    By symmetry I_{1-x}(b, a) = q (DLMF 8.17.4), so s = log((1 - x) / x) is
    _mp_betaincinv_logit(b, a, q), which works with q itself for q <= 1/2, and
    x = 1 / (1 + e^s). x = 1 at q = 0 and x = 0 at q = 1 (the ends of the support)."""
    if q == 0 or q == 1:
        return 1 - q
    s = _mp_betaincinv_logit(b, a, q)
    with mpmath.extradps(20):
        return 1 / (1 + mpmath.exp(s))


def _mp_f_isf(d1: mpmath.mpf, d2: mpmath.mpf, q: mpmath.mpf) -> mpmath.mpf:
    """The x with 1 - F(x; d1, d2) = q (0 < q <= 1): with y = d2 / (d1 x + d2),
    1 - F(x) = I_y(d2/2, d1/2), so x = (d2 / d1) (1 - y) / y = (d2 / d1) e^-s for
    s = log(y / (1 - y)) = _mp_betaincinv_logit(d2/2, d1/2, q). isf(1) = 0."""
    if q == 1:
        return mpmath.mpf(0)
    s = _mp_betaincinv_logit(d2 / 2, d1 / 2, q)
    with mpmath.extradps(20):
        return d2 / d1 * mpmath.exp(-s)


BETA_ISF = Spec(
    name="beta_isf",
    description=(
        "Beta distribution inverse survival function: the x with 1 - I_x(a, b) = q "
        "(the inverse of the complemented regularized incomplete beta function)"
    ),
    inputs=("a", "b", "q"),
    tolerance=2e-13,
    tolerance_reason=(
        "betaincinv's tolerance, by the same rule: rounding L = log x to a double changes x by "
        "|L| times 2^-53; the largest |L| at a normal value on this grid is 357.4 (a = 0.1, "
        "b = 1e5, q = 1 - 1e-15). A subnormal q is an exact double, and a plain double evaluation "
        "of the logarithm of the tail meets the tolerance at every one (tested). SciPy fails 55 "
        "points, all with q <= 1e-300: NaN at 28, and up to a factor of 34 off (0.25 instead of "
        "0.0074 at a = 0.5, b = 1e5, q = 5e-324)"
    ),
    grid_description=(
        "a, b in {0.1, 0.5, 1, 2, 10, 100, 1e5} (every pair) x "
        f"{_ISF_Q_DESCRIPTION}; the value is 1 at q = 0 and 0 at q = 1 (the ends of the support, "
        "so not poles); for small b the values for small q round to 1, and for small a those for "
        "q near 1 are below the smallest double"
    ),
    grid=_beta_isf_grid,
    mpmath_fn=_mp_beta_isf,
    scipy_name="scipy.stats.beta.isf",
    scipy_fn=lambda a, b, q: st.beta.isf(q, a, b),
)

F_ISF = Spec(
    name="f_isf",
    description="F (Fisher-Snedecor) distribution inverse survival function: 1 - F(x; d1, d2) = q",
    inputs=("d1", "d2", "q"),
    tolerance=2e-13,
    tolerance_reason=(
        "f_ppf's tolerance, by the same rule: rounding L = log x to a double changes x by |L| "
        "times 2^-53. The largest |L| at a normal value on this grid is 708.4 (d2 = 2, "
        "q = 2^-1022, x = 4.5e307), so up to 7.9e-14 is unavoidable; 2e-13 allows 2.5x that. "
        "A plain double evaluation of the logarithm of the tail meets the tolerance at every "
        "subnormal q (tested). SciPy has no direct method here and fails 386 points: it inverts "
        "the cdf at the rounded 1 - q, which gives inf for every q <= 1e-20 (294 points) and up "
        "to 3.3e-7 relative error at q = 1e-10"
    ),
    grid_description=(
        "d1, d2 in {0.5, 1, 2, 5, 30, 1000, 1e5} (every pair) x "
        f"{_ISF_Q_DESCRIPTION}; q = 0 is tagged pole (+inf) and the value is 0 at q = 1; for "
        "small d2 the values for the smallest q exceed the largest double (tagged overflow)"
    ),
    grid=_f_isf_grid,
    mpmath_fn=_mp_f_isf,
    scipy_name="scipy.stats.f.isf",
    scipy_fn=lambda d1, d2, q: st.f.isf(q, d1, d2),
    input_tags=_unbounded_isf_tags,
)

# --- studentized_range_sf and studentized_range_ppf ------------------------------

# Q = R / S: R is the range of k independent standard normals, S^2 an independent
# chi-squared(df) / df (S = 1 for df = inf). Tukey's test compares k means with it.
_STUDENTIZED_K = (2.0, 3.0, 5.0, 10.0, 20.0)
# SciPy switches to df = inf at 1e5, R's ptukey and its ports above 25000.
_STUDENTIZED_DF = (1.0, 2.0, 3.0, 5.0, 10.0, 30.0, 100.0, 1000.0, 1e5, math.inf)
_STUDENTIZED_Q = (0.0, 0.1, 0.5, 1.0, 2.0, 3.0, 3.5, 4.0, 5.0, 8.0, 15.0, 30.0, 50.0, 100.0, 1e4)
_STUDENTIZED_P = (0.0, 1e-10, 1e-5, 0.01, 0.1, 0.5, 0.9, 0.95, 0.99, 0.999,
                  1 - 1e-5, 1 - 1e-10, 1 - 1e-15, 1.0)  # fmt: skip

# Digits the normal range's integral carries beyond the accuracy it aims at: 10 for
# the smallest quantile of the grid (a range of 1e-10 is a difference of two nearly
# equal cdf values), the rest for the sums.
_RANGE_GUARD_DIGITS = 22


def _range_step(digits: int) -> mpmath.mpf:
    """The step of the trapezoidal rule for the range's integral. Its integrand is entire;
    k normal factors grow like exp(k y^2 / 2) at height y above the real axis, so the
    rule's error is about exp(-2 pi^2 / (k h^2)) (Trefethen & Weideman, SIAM Review 56
    (2014), 385, section 5), here 10^-(digits + 5) at the largest k."""
    return mpmath.pi * mpmath.sqrt(2 / (max(_STUDENTIZED_K) * (digits + 5) * mpmath.log(10)))


# Nodes already computed, by their arguments. They are the same for every point of a
# dataset; without them each point would take as long as all of them together.
_RANGE_NODES: dict[tuple[int, int], tuple[mpmath.mpf, int, mpmath.mpf, int]] = {}
_STUDENTIZED_NODES: dict[
    tuple[Fraction, int, int],
    tuple[mpmath.mpf, mpmath.mpf, dict[int, tuple[mpmath.mpf, mpmath.mpf]]],
] = {}


def _range_node(i: int, digits: int) -> tuple[mpmath.mpf, int, mpmath.mpf, int]:
    """z = i h, Phi(z), h phi(z) and h phi(z) again, the integers in units of
    2^-prec. Only called by _mp_range_tails, whose precision depends on digits alone."""
    if (i, digits) not in _RANGE_NODES:
        h = _range_step(digits)
        weight = h * mpmath.npdf(i * h)
        fixed = [int(mpmath.ldexp(v, mpmath.mp.prec)) for v in (mpmath.ncdf(i * h), weight)]
        _RANGE_NODES[i, digits] = i * h, fixed[0], weight, fixed[1]
    return _RANGE_NODES[i, digits]


def _power_and_difference(a: int, b: int, m: int, bits: int) -> tuple[int, int]:
    """c^m and (a^m - c^m) / (a - c) for c = a - b, by binary powering, in fixed
    point (units of 2^-bits). Every term of the second is positive, so nothing cancels
    however small b is."""
    c = a - b
    power_a, power_c, quotient = a, c, 1 << bits
    for bit in bin(m)[3:]:
        quotient = quotient * (power_a + power_c) >> bits
        power_a, power_c = power_a * power_a >> bits, power_c * power_c >> bits
        if bit == "1":
            quotient = power_a + (quotient * c >> bits)
            power_a, power_c = power_a * a >> bits, power_c * c >> bits
    return power_c, quotient


def _mp_range_tails(w: mpmath.mpf, digits: int) -> dict[int, tuple[mpmath.mpf, mpmath.mpf]]:
    """{k: (P(R <= w), P(R > w))} for the range R of k standard normals, w > 0, for every k
    of the grid at once (they share the normal cdf values, nearly all of the work).

    P(R <= w) = k int phi(z) (Phi(z) - Phi(z - w))^(k-1) dz, z being the largest value
    (Harter, Ann. Math. Stat. 31 (1960), 1122). Subtracting this from the same integral with
    w = inf, which is 1, gives P(R > w) = k int phi(z) (Phi(z)^(k-1) -
    (Phi(z) - Phi(z - w))^(k-1)) dz, whose terms are positive, so the far tail keeps its
    digits. Trapezoidal rule from z = w / 2 outwards (the peak for k = 2)."""
    with mpmath.workdps(digits + _RANGE_GUARD_DIGITS):
        bits = mpmath.mp.prec
        negligible = 10 ** (digits + 5)
        ks = [int(k) for k in _STUDENTIZED_K]
        below, above = dict.fromkeys(ks, 0), dict.fromkeys(ks, 0)
        start = int(mpmath.nint(w / 2 / _range_step(digits)))
        scale = None
        for nodes in (itertools.count(start, -1), itertools.count(start + 1)):
            for i in nodes:
                z, cdf, weight, weight_fixed = _range_node(i, digits)
                far = mpmath.ncdf(z - w)
                product = weight * far
                if scale is None:
                    scale = product
                product = int(mpmath.ldexp(product / scale, bits))
                far = int(mpmath.ldexp(far, bits))
                done = True
                for k in ks:
                    power, quotient = _power_and_difference(cdf, far, k - 1, bits)
                    power *= weight_fixed
                    quotient *= product
                    below[k] += power
                    above[k] += quotient
                    done = (
                        done
                        and power * negligible <= below[k]
                        and quotient * negligible <= above[k]
                    )
                if done:
                    break
        tails = {}
        for k in ks:
            sf = scale * mpmath.ldexp(k * above[k], -2 * bits)
            # Far out the first integral's mass lies away from w / 2 and is not summed.
            cdf = 1 - sf if 2 * sf < 1 else mpmath.ldexp(k * below[k], -2 * bits)
            tails[k] = (cdf, sf)
        return tails


def _studentized_node(
    v: Fraction, shift: int, digits: int
) -> tuple[mpmath.mpf, mpmath.mpf, dict[int, tuple[mpmath.mpf, mpmath.mpf]]]:
    """Node v (a multiple of a power of 1/2) of the outer integral: log w = v -
    exp(-v - shift), its derivative in v, and the range's tails at w. The nodes do not
    depend on q, df or k, and a coarser step's nodes are among a finer one's, so the points of a
    dataset share them. Only called by _mp_studentized_range, whose precision depends on
    digits alone."""
    if (v, shift, digits) not in _STUDENTIZED_NODES:
        x = mpmath.mpf(v.numerator) / v.denominator
        e = mpmath.exp(-x - shift)
        tails = _mp_range_tails(mpmath.exp(x - e), digits)
        _STUDENTIZED_NODES[v, shift, digits] = x - e, 1 + e, tails
    return _STUDENTIZED_NODES[v, shift, digits]


def _mp_studentized_range(k: mpmath.mpf, df: mpmath.mpf, q: mpmath.mpf, upper: bool) -> mpmath.mpf:
    """P(Q > q) (upper) or P(Q <= q) for q > 0, neither formed as 1 minus the other.

    The mean of P(R > q s) over the density of S (Harter 1960): with w = q s,
    int f(w / q) P(R > w) dw / q, f(s) = 2 (df/2)^(df/2) / Gamma(df/2) s^(df-1)
    exp(-df s^2 / 2). Trapezoidal rule in v, log w = v - exp(-v - shift): the integrand then
    falls off doubly exponentially at both ends. For the density of log S alone a step h leaves
    a relative error of about 2 |Gamma(df/2 + i pi / h) / Gamma(df/2)| (its Fourier transform,
    by Poisson's summation formula), which chooses h; P(R > w) is as smooth.

    The quadrature aims at half the working digits: 25 at a precision of 50 and 50 at
    100, both beyond the 17 of a double. The two use different nodes, so
    their agreement checks it.
    """
    digits = mpmath.mp.dps // 2
    tail = 1 if upper else 0
    if mpmath.isinf(df):
        return _mp_range_tails(q, digits)[int(k)][tail]
    with mpmath.workdps(digits + 15):
        n = df / 2
        log_c = n * mpmath.log(n) - mpmath.loggamma(n)
        level = 0
        while mpmath.re(
            mpmath.loggamma(mpmath.mpc(n, mpmath.ldexp(mpmath.pi, level)))
        ) - mpmath.loggamma(n) > -(digits + 5) * mpmath.log(10):
            level += 1
        shift = 4 if q >= 0.1 else 25  # the nodes thin out below w = exp(-shift)
        log_q = mpmath.log(q)
        # About the peak: P(R > w) falls like exp(-w^2 / 4).
        peak = log_q - mpmath.log1p(q * q / (2 * df)) / 2 if upper else log_q
        start = int(mpmath.nint(mpmath.ldexp(peak, level)))
        negligible = mpmath.mpf(10) ** (-digits - 5)
        total = mpmath.mpf(0)
        for nodes in (itertools.count(start, -1), itertools.count(start + 1)):
            for j in nodes:
                log_w, slope, tails = _studentized_node(Fraction(j, 2**level), shift, digits)
                log_s = log_w - log_q
                density = 2 * mpmath.exp(log_c + df * (log_s - mpmath.exp(2 * log_s) / 2))
                term = density * slope * tails[int(k)][tail]
                total += term
                if term <= negligible * total:
                    break
        return mpmath.ldexp(total, -level)


def _mp_studentized_range_sf(k: mpmath.mpf, df: mpmath.mpf, q: mpmath.mpf) -> mpmath.mpf:
    return mpmath.mpf(1) if q == 0 else _mp_studentized_range(k, df, q, upper=True)


def _mp_studentized_range_ppf(k: mpmath.mpf, df: mpmath.mpf, p: mpmath.mpf) -> mpmath.mpf:
    """The q with P(Q <= q) = p (0 <= p < 1), on the smaller tail (1 - p is exact for
    a double p): bisection on log q to 1e-2 at low precision, then the secant method on
    the logarithm of the tail at the full one. ppf(0) = 0."""
    if p == 0:
        return mpmath.mpf(0)
    upper = 2 * p > 1
    target = 1 - p if upper else p

    def too_large(u: mpmath.mpf) -> bool:
        tail = _mp_studentized_range(k, df, mpmath.exp(u), upper)
        return tail < target if upper else tail > target

    with mpmath.workdps(_BRACKET_DPS):
        lo = hi = mpmath.mpf(1)
        step = mpmath.mpf(1) / 2
        while too_large(lo):
            lo -= step
            step *= 2
        step = mpmath.mpf(1) / 2
        while not too_large(hi):
            hi += step
            step *= 2
        while hi - lo > mpmath.mpf(1) / 100:
            mid = (lo + hi) / 2
            lo, hi = (lo, mid) if too_large(mid) else (mid, hi)

    def g(u: mpmath.mpf) -> mpmath.mpf:
        return mpmath.log(_mp_studentized_range(k, df, mpmath.exp(u), upper) / target)

    g_lo, g_hi = g(lo), g(hi)
    for _ in range(50):
        lo, g_lo, hi = hi, g_hi, hi - g_hi * (hi - lo) / (g_hi - g_lo)
        if abs(hi - lo) <= mpmath.mpf(10) ** -int(mpmath.mp.dps * 0.4):
            return mpmath.exp(hi)
        g_hi = g(hi)
    raise ArithmeticError(f"studentized_range_ppf({k}, {df}, {p}) did not converge")


def _scipy_studentized_range_ppf(k: float, df: float, p: float) -> float:
    """SciPy's quantile, or NaN where its root search gives up with an exception."""
    try:
        return st.studentized_range.ppf(p, k, df)
    except (RuntimeError, ValueError):
        return math.nan


def _studentized_range_sf_grid() -> list[tuple[float, float, float]]:
    return list(itertools.product(_STUDENTIZED_K, _STUDENTIZED_DF, _STUDENTIZED_Q))


def _studentized_range_ppf_grid() -> list[tuple[float, float, float]]:
    # Without df = 1e5: every quantile there needs a few hundred nodes of its own, which
    # would take longer than all other points together.
    df = [v for v in _STUDENTIZED_DF if v != 1e5]
    return list(itertools.product(_STUDENTIZED_K, df, _STUDENTIZED_P))


def _studentized_range_ppf_tags(k: float, df: float, p: float) -> list[str]:
    # The quantile is +inf at p = 1; at p = 0 it is 0, the end of the support.
    return [POLE] if p == 1.0 else []


STUDENTIZED_RANGE_SF = Spec(
    name="studentized_range_sf",
    description=(
        "Studentized range distribution survival function P(Q > q) for k group means and df "
        "error degrees of freedom, the p-value of Tukey's test"
    ),
    inputs=("k", "df", "q"),
    tolerance=4e-13,
    tolerance_reason=(
        "norm_sf's tolerance, by the same rule: rounding a quantity proportional to q (such as "
        "q / sqrt(2), or w in exp(-w^2 / 4)) to a double changes the value by the condition number "
        "|q f(q) / P(Q > q)| times 2^-53. It is about q^2 / 2 for large df, tends to df in the "
        "power-law tail and reaches 1251 at a normal result on this grid (df = inf, q = 50), so "
        "up to 1.4e-13 is unavoidable; 4e-13 allows 2.9x that. A plain double evaluation of the "
        "double integral meets it at every point (tested). SciPy fails 289 points: it takes "
        "1 - cdf, which has an absolute error of up to 5e-13 and leaves no digit of a small tail "
        "(0 at 67 points), it returns 0 to 1.8e-14 instead of 9.0e-5 to 3.0e-4 at df = 1, q = 1e4, "
        "and it treats df = 1e5 as infinite (61 points, up to 4.4e-4 off where the value is above 1e-3)"
    ),
    grid_description=(
        "k in {2, 3, 5, 10, 20} x df in {1, 2, 3, 5, 10, 30, 100, 1e3, 1e5, inf} x q in {0, 0.1, "
        "0.5, 1, 2, 3, 3.5, 4, 5, 8, 15, 30, 50, 100, 1e4}; the value is 1 at q = 0 (the end of the support)"
    ),
    grid=_studentized_range_sf_grid,
    mpmath_fn=_mp_studentized_range_sf,
    scipy_name="scipy.stats.studentized_range.sf",
    scipy_fn=lambda k, df, q: st.studentized_range.sf(q, k, df),
)

STUDENTIZED_RANGE_PPF = Spec(
    name="studentized_range_ppf",
    description=(
        "Studentized range distribution quantile function, the q with P(Q <= q) = p, the "
        "critical value of Tukey's test"
    ),
    inputs=("k", "df", "p"),
    tolerance=2e-13,
    tolerance_reason=(
        "The tolerance of the other quantiles (t_ppf, f_ppf). The value is q = exp(L) with |L| at "
        "most 35.6 on this grid (k = 20, df = 1, p = 1 - 1e-15), so rounding L costs at most 7.9e-15, and "
        "the quantile is better conditioned than the tail it inverts: an error of the tail "
        "probability is divided by |q f(q) / P(Q > q)|, about df or more in the upper tail, and by "
        "about k - 1 in the lower one. A plain double evaluation of the double integral meets it at every "
        "point (tested). SciPy fails 244 points: it inverts its cdf, whose absolute error of up to "
        "5e-13 matters for p = 1e-10 and 1e-5 (up to 6.5e-5 off) and above all for p near 1 (at p = "
        "1 - 1e-5 up to 97% off and at 1 - 1e-15 without any digit or, 6 times, without an answer); between "
        "p = 0.01 and 0.99 it is within 5.6e-12"
    ),
    grid_description=(
        "k in {2, 3, 5, 10, 20} x df in {1, 2, 3, 5, 10, 30, 100, 1e3, inf} x p in {0, 1e-10, "
        "1e-5, 0.01, 0.1, 0.5, 0.9, 0.95, 0.99, 0.999, and the doubles nearest 1 - 1e-5, 1 - 1e-10, 1 - 1e-15, 1}; p = 1 is "
        "tagged pole (+inf) and the value is 0 at p = 0 (the end of the support)"
    ),
    grid=_studentized_range_ppf_grid,
    mpmath_fn=_mp_studentized_range_ppf,
    scipy_name="scipy.stats.studentized_range.ppf",
    scipy_fn=_scipy_studentized_range_ppf,
    input_tags=_studentized_range_ppf_tags,
)

# --- interquartile range, mode, moments and intervals, multivariate normal --------

# The methods of the quartiles, by code: scipy.stats.iqr's `interpolation`.
_IQR_METHODS = ("linear", "lower", "higher", "midpoint", "nearest")
_IQR_N = (*range(1, 13), 20, 50, 100)
_IQR_TIES = (
    (2.0, 1.0, 9.0, 2.0, 5.0, 1.0, 2.0),
    (3.0, -1.0, 3.0, 0.0, -1.0, 3.0, 0.0, 3.0, 2.0, -1.0),
    (0.1,) * 7,
)
# Near the largest double: a sum of two values overflows, and in the second sample
# some of the ranges themselves do (tagged overflow).
_IQR_LARGE = ((1.5e308, 1e308, 1.7e308, 1.2e308), (1.2e308, -1.5e308, 1.5e308, -1.2e308))
_IQR_OFFSET_N = (3, 4, 6, 7, 10, 30)


def _iqr_grid() -> list[tuple[tuple[float, ...], float]]:
    samples = [_ttest_sample(n, 0.0) for n in _IQR_N]
    samples += _IQR_TIES
    samples += [
        tuple(s * v for v in _ttest_sample(n, 0.0)) for s in (1e-300, 1e300) for n in (6, 7)
    ]
    samples += _IQR_LARGE
    return [(x, float(m)) for x in samples for m in range(len(_IQR_METHODS))]


def _iqr_offset_grid() -> list[tuple[tuple[float, ...], float]]:
    # lower, higher and nearest are one subtraction of two values, right at any offset.
    return [
        (_ttest_sample(n, loc), float(_IQR_METHODS.index(m)))
        for loc in (1e4, 1e8)
        for n in _IQR_OFFSET_N
        for m in ("linear", "midpoint")
    ]


def _iqr_terms(x: list, method: float) -> tuple[Fraction, Fraction]:
    """The quartiles (Q1, Q3), exactly: the order statistics around h = (n - 1) p, p = 1/4
    and 3/4, combined by the method; nearest takes the even index at h = k + 1/2."""
    s = sorted(Fraction(float(v)) for v in x)
    name = _IQR_METHODS[int(method)]
    quartiles = []
    for p in (Fraction(1, 4), Fraction(3, 4)):
        h = (len(s) - 1) * p
        low, high = math.floor(h), math.ceil(h)
        weight = {
            "linear": h - low,
            "lower": Fraction(0),
            "higher": Fraction(1),
            "midpoint": Fraction(1, 2),
            "nearest": Fraction(round(h) - low),  # Fraction rounds half to even
        }[name]
        quartiles.append(s[low] + weight * (s[high] - s[low]))
    return quartiles[0], quartiles[1]


def _mp_iqr(x: list[mpmath.mpf], method: mpmath.mpf) -> mpmath.mpf:
    q1, q3 = _iqr_terms(x, method)
    return _mp_fraction(q3 - q1)


def iqr_rounding_bound(x: tuple[float, ...], method: float) -> float:
    """What a careful double-precision method may lose: Q3 - Q1 written as
    (x_c - x_a) + w3 (x_d - x_c) - w1 (x_b - x_a), with a, b the indices around the first
    quartile and c, d those around the third. Each difference of two inputs is off by
    2^-53 of itself, each product and each of the two sums by as much again, so the
    bound is 4 2^-53 times the sum of the terms' sizes over the result. The offset of the data
    does not count. 0 where the range is 0 (all four values equal)."""
    s = sorted(Fraction(v) for v in x)
    q1, q3 = _iqr_terms(x, method)
    if q1 == q3:
        return 0.0
    h1, h3 = Fraction(len(s) - 1, 4), Fraction(3 * (len(s) - 1), 4)
    a, c = s[math.floor(h1)], s[math.floor(h3)]
    return float(4 * ((c - a) + (q3 - c) + (q1 - a)) / (q3 - q1)) * 2.0**-53


def _sc_iqr(x: list[float], method: float) -> float:
    return float(st.iqr(x, interpolation=_IQR_METHODS[int(method)]))


# Whole numbers: the crates' mode functions take integers.
_MODE_SAMPLES = (
    (7.0,),
    (4.0, 4.0, 4.0),
    (3.0, 1.0, 2.0),  # every value once: the smallest
    (1.0, 2.0, 2.0, 3.0, 3.0, 4.0),  # a tie: the smaller
    (3.0, 3.0, -2.0, 5.0, -2.0, 0.0),
    (0.0, -1.0, 0.0, -1.0, -1.0),
    (2.0**53, 2.0**53 - 1, 2.0**53, 2.0**53 - 1, 2.0**53 - 1),  # neighbouring large values
    (-(2.0**53), 2.0**53, -(2.0**53), 1.0),
)
_MODE_N = (10, 30, 100)
_MODE_LEVELS = (3, 7, 50)


def _mode_grid() -> list[tuple[tuple[float, ...]]]:
    patterns = [
        tuple(float(7919 * i % 1000 % k - k // 2) for i in range(n))
        for n in _MODE_N
        for k in _MODE_LEVELS
    ]
    return [(x,) for x in (*_MODE_SAMPLES, *patterns)]


def _mp_mode(x: list[mpmath.mpf]) -> tuple[mpmath.mpf, mpmath.mpf]:
    """The most frequent value, the smallest one of a tie, and its count."""
    count = max(x.count(v) for v in x)
    return min(v for v in x if x.count(v) == count), mpmath.mpf(count)


def _sc_mode(x: list[float]) -> tuple[float, float]:
    r = st.mode(x)
    return float(r.mode), float(r.count)


# Raw moments E[X^n] for the orders the crates' mean, variance and skewness give.
_MOMENT_ORDERS = (1.0, 2.0, 3.0)
_NORM_MOMENT_LOC = (0.0, 1e-5, 1.0, -2.5, 10.0)
_NORM_MOMENT_SCALE = (1e-10, 0.5, 1.0, 3.0, 1e3)
_NORM_MOMENT_WIDE = ((0.0, 1e150), (0.0, 1e-150), (0.0, 1e200), (1.0, 1e-200), (-1e150, 1e150))


def _norm_moment_grid() -> list[tuple[float, float, float]]:
    pairs = [(m, s) for m in _NORM_MOMENT_LOC for s in _NORM_MOMENT_SCALE]
    points = [(n, m, s) for n in _MOMENT_ORDERS for m, s in pairs]
    return points + [(n, m, s) for n in _MOMENT_ORDERS[:2] for m, s in _NORM_MOMENT_WIDE]


def _mp_raw_moment(order: mpmath.mpf, loc: mpmath.mpf, var: mpmath.mpf | None) -> mpmath.mpf:
    """E[X^n] for n = 1, 2, 3 from the mean and variance of a distribution symmetric
    about its mean: m, m^2 + v, m^3 + 3 m v (its third central moment is 0)."""
    if order == 1:
        return loc
    return loc**2 + var if order == 2 else loc * (loc**2 + 3 * var)


def _mp_norm_moment(order: mpmath.mpf, loc: mpmath.mpf, scale: mpmath.mpf) -> mpmath.mpf:
    return _mp_raw_moment(order, loc, scale**2)


# Degrees of freedom around the limits 1, 2, 3 below which a moment does not exist
# (with the doubles next above 2 and 3), and towards the normal distribution.
_T_MOMENT_DF = (
    0.5, 1.0, 1.5, 2.0, 2.0 + 2.0**-51, 2.5, 3.0, 3.0 + 2.0**-51, 3.5, 5.0, 10.0, 30.0, 1e3,
    1e10, 1e20, math.inf,
)  # fmt: skip
_T_MOMENT_PAIRS = ((0.0, 1.0), (1.0, 2.0), (-10.0, 0.5))
_T_MOMENT_WIDE = ((0.0, 1e150), (0.0, 1e-150))


def _t_moment_grid() -> list[tuple[float, float, float, float]]:
    points = [
        (n, df, m, s) for n in _MOMENT_ORDERS for df in _T_MOMENT_DF for m, s in _T_MOMENT_PAIRS
    ]
    return points + [(2.0, df, m, s) for df in (2.5, 5.0, 1e10, 1e20) for m, s in _T_MOMENT_WIDE]


def _t_moment_tags(order: float, df: float, _loc: float, _scale: float) -> list[str]:
    # The n-th moment exists only for df > n; below, it is infinite or undefined.
    return [POLE] if df <= order else []


def _mp_t_moment(
    order: mpmath.mpf, df: mpmath.mpf, loc: mpmath.mpf, scale: mpmath.mpf
) -> mpmath.mpf:
    if order == 1:
        return loc
    var = scale**2 if mpmath.isinf(df) else scale**2 * df / (df - 2)
    return _mp_raw_moment(order, loc, var)


# Central intervals. The two levels (1 -+ c) / 2 are what a quantile function is given: they
# are exact doubles when c is a multiple of 2^-52, which the c closest to 0 and 1 are made to be;
# for the ordinary c their rounding is counted in norm_interval_rounding_bound.
_INTERVAL_C = (
    0.0, *(round(c * 2**52) / 2**52 for c in (1e-10, 1e-5)), 0.01, 0.1, 0.25, 0.5, 0.6827, 0.8, 0.9,
    0.95, 0.99, 0.999, *(1 - round(q * 2**52) / 2**52 for q in (1e-6, 1e-10, 1e-15)), 1.0,
)  # fmt: skip
_INTERVAL_PAIRS = (
    (0.0, 1.0), (10.0, 2.0), (-3.0, 0.5), (1.0, 1e-3), (1e6, 1.0), (0.0, 1e-200), (0.0, 1e200),
)  # fmt: skip


def _norm_interval_grid() -> list[tuple[float, float, float]]:
    return [(c, m, s) for c in _INTERVAL_C for m, s in _INTERVAL_PAIRS]


def _norm_interval_tags(confidence: float, _loc: float, _scale: float) -> list[str]:
    # The interval of probability 1 is the whole line.
    return [POLE] if confidence == 1 else []


def _mp_norm_interval(
    confidence: mpmath.mpf, loc: mpmath.mpf, scale: mpmath.mpf
) -> tuple[mpmath.mpf, mpmath.mpf]:
    half_width = -scale * _mp_norm_ppf((1 - confidence) / 2)
    return loc - half_width, loc + half_width


def norm_interval_rounding_bound(confidence: float, loc: float, scale: float) -> float:
    """What two quantiles at the rounded levels (1 - c) / 2 and (1 + c) / 2 may lose in the worse limit,
    relative to it: the levels' rounding errors e divided by the density, and
    3 roundings of the quantile z (its own, the product, the sum) with 2^-53 |loc|."""
    c = Fraction(confidence)
    levels = [((1 - confidence) / 2, (1 - c) / 2), ((1 + confidence) / 2, (1 + c) / 2)]
    bounds = []
    for (level, exact), limit in zip(
        levels, _mp_norm_interval(*map(mpmath.mpf, (confidence, loc, scale))), strict=True
    ):
        z = (limit - loc) / scale
        shift = abs(_mp_fraction(Fraction(level) - exact)) / mpmath.npdf(z)
        size = scale * (shift + 3 * abs(z) * mpmath.mpf(2) ** -53) + abs(loc) * mpmath.mpf(2) ** -53
        bounds.append(float(size / abs(limit)) if limit else 0.0)
    return max(bounds)


def _sc_norm_interval(confidence: float, loc: float, scale: float) -> tuple[float, float]:
    lower, upper = st.norm.interval(confidence, loc=loc, scale=scale)
    return float(lower), float(upper)


# The t intervals: fewer levels and pairs than for the normal distribution, because every limit
# needs its own quantile at each df.
_T_INTERVAL_C = (
    0.0, round(1e-5 * 2**52) / 2**52, 0.1, 0.5, 0.6827, 0.9, 0.95, 0.99, 0.999,
    1 - round(1e-6 * 2**52) / 2**52, 1 - round(1e-15 * 2**52) / 2**52, 1.0,
)  # fmt: skip
_T_INTERVAL_DF = (1.0, 2.5, 5.0, 30.0, 1e3, 1e6)
_T_INTERVAL_PAIRS = ((0.0, 1.0), (10.0, 2.0), (1e6, 1.0))


def _t_interval_grid() -> list[tuple[float, float, float, float]]:
    return [
        (c, df, m, s) for c in _T_INTERVAL_C for df in _T_INTERVAL_DF for m, s in _T_INTERVAL_PAIRS
    ]


def _t_interval_tags(confidence: float, _df: float, _loc: float, _scale: float) -> list[str]:
    # The interval of probability 1 is the whole line.
    return [POLE] if confidence == 1 else []


def _mp_t_interval(
    confidence: mpmath.mpf, df: mpmath.mpf, loc: mpmath.mpf, scale: mpmath.mpf
) -> tuple[mpmath.mpf, mpmath.mpf]:
    half_width = -scale * _mp_t_ppf(df, (1 - confidence) / 2)
    return loc - half_width, loc + half_width


def t_interval_rounding_bound(confidence: float, df: float, loc: float, scale: float) -> float:
    """norm_interval_rounding_bound with t quantiles, whose own error in the tail is
    2^-53 |log |t|| (t_ppf's tolerance) and not only one rounding."""
    c = Fraction(confidence)
    levels = [((1 - confidence) / 2, (1 - c) / 2), ((1 + confidence) / 2, (1 + c) / 2)]
    limits = _mp_t_interval(*map(mpmath.mpf, (confidence, df, loc, scale)))
    unit = mpmath.mpf(2) ** -53
    bounds = []
    for (level, exact), limit in zip(levels, limits, strict=True):
        t = (limit - loc) / scale
        shift = abs(_mp_fraction(Fraction(level) - exact)) / _mp_t_pdf(mpmath.mpf(df), t)
        own = (2 + max(1, abs(mpmath.log(abs(t))) if t else 1)) * abs(t) * unit
        size = scale * (shift + own) + abs(loc) * unit
        bounds.append(float(size / abs(limit)) if limit else 0.0)
    return max(bounds)


def _sc_t_interval(confidence: float, df: float, loc: float, scale: float) -> tuple[float, float]:
    lower, upper = st.t.interval(confidence, df, loc=loc, scale=scale)
    return float(lower), float(upper)


# Covariance matrices, row by row. A point's distribution is `repeats` independent copies of
# one block: its covariance is block diagonal, so hundreds of dimensions need only a small block.
def _mvn_ar1(d: int) -> tuple[float, ...]:
    return tuple(0.5 ** abs(i - j) for i in range(d) for j in range(d))


def _mvn_dense(d: int) -> tuple[float, ...]:
    """The identity plus u u' with the t-test pattern u (products rounded once, symmetric)."""
    u = _ttest_sample(d, 1.0)
    return tuple(u[i] * u[j] + (i == j) for i in range(d) for j in range(d))


_MVN_BLOCKS = (
    (1.0,), (0.25,), (1.0, 0.5, 0.5, 2.0), (1.0, -0.9, -0.9, 1.0),
    *(f(d) for f in (_mvn_ar1, _mvn_dense) for d in (3, 5, 10)),
    # Different units: standard deviations 1e-6 and 1, correlation 1/2; variances 1e-20 and 1e20.
    (1e-12, 5e-7, 5e-7, 1.0), (1e-20, 0.0, 0.0, 1e20),
)  # fmt: skip
_MVN_T = (0.0, 1.0, 30.0)  # x this many standard deviations times the pattern from the mean
# (block, repeats): ordinary variances in many dimensions.
_MVN_MANY = (
    *(((1.0,), k) for k in (50.0, 100.0)),
    *(((1e-4,), k) for k in (10.0, 50.0, 100.0)),
    *(((100.0,), k) for k in (50.0, 150.0)),
    ((1.0, 0.5, 0.5, 2.0), 50.0),
)
# The block (1, 1/2; 1/2, 2) times s, repeated.
_MVN_SCALES = tuple((s, k) for s in (1e-200, 1e-40, 1e40, 1e200) for k in (1.0, 5.0))
_MVN_UNDEFINED = ((1.0, 1.0, 1.0, 1.0), (1.0, 2.0, 2.0, 1.0), (0.0,), (-1.0,))


def _mvn_point(cov: tuple[float, ...], mean: float, t: float, repeats: float) -> tuple:
    d = math.isqrt(len(cov))
    w = [((5601 * i + 17) % 997 - 498) / 1000 for i in range(d)]
    x = tuple(mean + t * math.sqrt(abs(cov[i * d + i])) * w[i] for i in range(d))
    return x, (mean,) * d, cov, repeats


def _mvn_grid() -> list[tuple]:
    points = [
        _mvn_point(c, m, t, 1.0) for c in _MVN_BLOCKS[:-2] for m in (0.0, 10.0) for t in _MVN_T
    ]
    points += [_mvn_point(c, 0.0, t, 1.0) for c in _MVN_BLOCKS[-2:] for t in _MVN_T]
    points += [_mvn_point(c, 0.0, t, k) for c, k in _MVN_MANY for t in (0.0, 1.0)]
    points.append(_mvn_point((1.0,), 0.0, 1.0, 400.0))
    base = _MVN_BLOCKS[2]
    points += [_mvn_point(tuple(s * v for v in base), 0.0, 1.0, k) for s, k in _MVN_SCALES]
    return points + [_mvn_point(c, 0.0, 1.0, 1.0) for c in _MVN_UNDEFINED]


# Nearly collinear variables: covariance a_i a_j (1 - e), variance a_i^2, a = 1 or the pattern.
_MVN_NEAR_E = (1e-5, 1e-6)
_MVN_NEAR_D = (2, 3, 4, 5, 6)
_MVN_NEAR_A = ((1.0,) * 6, (1.0, 2.0, 0.5, 3.0, 0.25, 1.5))


def _mvn_near_grid() -> list[tuple]:
    points = []
    for e in _MVN_NEAR_E:
        for d in _MVN_NEAR_D:
            for a in _MVN_NEAR_A:
                cov = tuple(
                    a[i] * a[j] * (1.0 if i == j else 1.0 - e) for i in range(d) for j in range(d)
                )
                # Along the line on which the variables lie: x = t a.
                points += [(tuple(t * v for v in a[:d]), (0.0,) * d, cov, 1.0) for t in (0.0, 1.0)]
    return points


def _mvn_ldl(cov: list) -> tuple[list[list[Fraction]], list[Fraction]]:
    """Sigma = L D L' exactly, L unit lower triangular; stops at a pivot that is not positive
    (then Sigma is not positive definite and D is shorter than Sigma)."""
    d = math.isqrt(len(cov))
    a = [[Fraction(float(v)) for v in cov[i * d : (i + 1) * d]] for i in range(d)]
    low, pivots = [[Fraction(int(i == j)) for j in range(d)] for i in range(d)], []
    for j in range(d):
        pivot = a[j][j] - sum(low[j][k] ** 2 * pivots[k] for k in range(j))
        if pivot <= 0:
            break
        pivots.append(pivot)
        for i in range(j + 1, d):
            low[i][j] = (a[i][j] - sum(low[i][k] * low[j][k] * pivots[k] for k in range(j))) / pivot
    return low, pivots


def _mvn_tags(x: tuple, _mean: tuple, cov: tuple, _repeats: float) -> list[str]:
    # No density: the covariance matrix is not positive definite.
    return [POLE] if len(_mvn_ldl(cov)[1]) < len(x) else []


def _mp_mvn_logpdf(x: list, mean: list, cov: list, repeats: mpmath.mpf) -> mpmath.mpf:
    """-(d log 2 pi + log det Sigma + (x - mu)' Sigma^-1 (x - mu)) / 2 for one block, times
    the number of blocks. Determinant and quadratic form exactly, from Sigma = L D L'."""
    low, pivots = _mvn_ldl(cov)
    z = []  # L z = x - mu
    for i, (v, m) in enumerate(zip(x, mean, strict=True)):
        z.append(Fraction(float(v)) - Fraction(float(m)) - sum(low[i][k] * z[k] for k in range(i)))
    det = math.prod(pivots, start=Fraction(1))
    q = sum((v * v / p for v, p in zip(z, pivots, strict=True)), start=Fraction(0))
    return (
        -repeats
        * (len(x) * mpmath.log(2 * mpmath.pi) + mpmath.log(_mp_fraction(det)) + _mp_fraction(q))
        / 2
    )


def mvn_rounding_bound(x: tuple, mean: tuple, cov: tuple, _repeats: float) -> float:
    """What a careful double-precision method may lose: the Cholesky factor C of Sigma, one
    triangular solve C w = z with z = x - mu, and log det = 2 sum log C_ii.

    With u = 2^-53 the computed factor is exact for a Sigma changed by up to (d + 1) u |C||C'| and
    the solve for a C changed by up to d u |C| (Higham 2002, theorems 10.3 and 8.5). To first order that moves
    log det by (d + 1) u sum |Sigma^-1| (|C||C'|) and the quadratic form q by (d + 1) u |y|'|C||C'||y| +
    2 d u |y|'|C||w|, y = Sigma^-1 z. The rounding of z adds 2 u sum |y_i z_i|, the sum of
    squares (d + 2) u q, the logarithms and their sum 2 u (d log 2 pi + sum |log D_i|).
    Copies of a block add nothing (a compensated or pairwise sum)."""
    d = len(x)
    low, pivots = _mvn_ldl(cov)
    c = mpmath.matrix(d, d)
    for i in range(d):
        for j in range(i + 1):
            c[i, j] = _mp_fraction(low[i][j]) * mpmath.sqrt(_mp_fraction(pivots[j]))
    z = mpmath.matrix([mpmath.mpf(v) - m for v, m in zip(x, mean, strict=True)])
    c_inv = c**-1
    w = c_inv * z
    y = c_inv.T * w
    size = c.apply(abs) * c.T.apply(abs)
    ay, aw = y.apply(abs), w.apply(abs)
    inverse = (c_inv.T * c_inv).apply(abs)
    det_error = (d + 1) * mpmath.fsum(
        inverse[i, j] * size[i, j] for i in range(d) for j in range(d)
    )
    q = mpmath.fsum(v * v for v in w)
    q_error = (d + 1) * (ay.T * size * ay)[0] + 2 * d * (ay.T * (c.apply(abs) * aw))[0]
    q_error += 2 * mpmath.fsum(abs(a * b) for a, b in zip(y, z, strict=True)) + (d + 2) * q
    logs = [d * mpmath.log(2 * mpmath.pi), *(mpmath.log(_mp_fraction(p)) for p in pivots)]
    log_error = 2 * mpmath.fsum(abs(v) for v in logs)
    return float((det_error + q_error + log_error) / abs(mpmath.fsum(logs) + q)) * 2.0**-53


def _sc_mvn_logpdf(x: list[float], mean: list[float], cov: list[float], repeats: float) -> float:
    k, d = int(repeats), len(x)
    sigma = np.kron(np.eye(k), np.reshape(cov, (d, d)))
    try:
        return float(st.multivariate_normal.logpdf(np.tile(x, k), np.tile(mean, k), sigma))
    except (ValueError, np.linalg.LinAlgError):
        return math.nan  # SciPy refuses the matrix: not positive definite, or singular to it


IQR = Spec(
    name="iqr",
    description=(
        "Interquartile range Q3 - Q1 with scipy.stats.iqr's five interpolation methods: 0 linear, "
        "1 lower, 2 higher, 3 midpoint, 4 nearest"
    ),
    inputs=("x", "method"),
    tolerance=1e-13,
    tolerance_reason=(
        "The quartile indices (n - 1) / 4 and 3 (n - 1) / 4 are exact in double arithmetic, so "
        "only the interpolation rounds. Written with differences of the values around the "
        "quartiles, a careful method is off by at most 4 2^-53 times the size of its terms over the "
        "result (iqr_rounding_bound); the largest bound on this grid is 9.7e-15 (n = 3, higher). "
        "1e-13, the usual tolerance, is above it (tested, also with a plain double evaluation). "
        "SciPy's worst error is 5.0e-16, except that it gives NaN for the midpoint of values "
        "near 1.5e308, whose sum overflows"
    ),
    grid_description=(
        "x_i = ((7919 i) mod 1000 - 500) / 1000, i = 0..n-1, for n = 1..12, 20, 50, 100; (2, 1, 9, "
        "2, 5, 1, 2), (3, -1, 3, 0, -1, 3, 0, 3, 2, -1) and 0.1 seven times; the n = 6 and 7 "
        "samples times 1e-300 and 1e300; (1.5e308, 1e308, 1.7e308, 1.2e308) and (1.2e308, "
        "-1.5e308, 1.5e308, -1.2e308), whose range can exceed the largest double (tagged "
        "overflow); each with the five methods. nearest rounds the index k + 1/2 to the even "
        "neighbour, as NumPy does (n = 3, 7, 11, ...)"
    ),
    grid=_iqr_grid,
    mpmath_fn=_mp_iqr,
    scipy_name="scipy.stats.iqr",
    scipy_fn=_sc_iqr,
)

IQR_OFFSET = Spec(
    name="iqr_offset",
    description="Interquartile range (as iqr) of samples far from 0 compared with their spread",
    inputs=("x", "method"),
    tolerance=1e-13,
    tolerance_reason=(
        "As for iqr: the inputs are exact and the range depends only on their differences, each "
        "rounded once, so the distance from 0 costs nothing that double precision forces (the "
        "rule of skew_offset). The largest bound of iqr_rounding_bound is 2.2e-15 (tested, also "
        "with a plain double evaluation). A method that forms Q1 and Q3 first and then subtracts "
        "loses about |x| 2^-53 / (Q3 - Q1). A dataset of its own, so that this loss is seen apart "
        "from iqr's results. SciPy is such a method and fails 13 points, by up to 7.4e-8"
    ),
    grid_description=(
        "x_i = loc + ((7919 i) mod 1000 - 500) / 1000, i = 0..n-1, n in {3, 4, 6, 7, 10, 30}, loc "
        "in {1e4, 1e8}, methods 0 (linear) and 3 (midpoint); the others are one subtraction"
    ),
    grid=_iqr_offset_grid,
    mpmath_fn=_mp_iqr,
    scipy_name="scipy.stats.iqr",
    scipy_fn=_sc_iqr,
)

MODE = Spec(
    name="mode",
    description="The most frequent value of a sample, the smallest one of a tie, and its count",
    inputs=("x",),
    outputs=("mode", "count"),
    tolerance=0.0,
    tolerance_reason="A value of the sample and a count: both exact. SciPy passes every point",
    grid_description=(
        "whole numbers, because the crates' mode functions take integers: (7), (4, 4, 4), (3, 1, "
        "2), (1, 2, 2, 3, 3, 4), (3, 3, -2, 5, -2, 0), (0, -1, 0, -1, -1), five values 2^53 and "
        "2^53 - 1, (-2^53, 2^53, -2^53, 1), and ((7919 i) mod 1000) mod k - floor(k / 2), i = "
        "0..n-1, for n in {10, 30, 100}, k in {3, 7, 50}"
    ),
    grid=_mode_grid,
    mpmath_fn=_mp_mode,
    scipy_name="scipy.stats.mode",
    scipy_fn=_sc_mode,
)

NORM_MOMENT = Spec(
    name="norm_moment",
    description="Raw moment E[X^n] of the normal distribution with mean loc and sd scale",
    inputs=("order", "loc", "scale"),
    tolerance=1e-13,
    tolerance_reason=(
        "loc, loc^2 + scale^2 and loc^3 + 3 loc scale^2: products and one sum of terms of the "
        "same sign, so nothing cancels and a few units of 2^-53 are all that is lost. 1e-13 "
        "as for the other functions; SciPy's worst error is 2.3e-16"
    ),
    grid_description=(
        "order 1, 2, 3 (what a mean, a variance and a skewness give) x loc in {0, 1e-5, 1, -2.5, "
        "10} x scale in {1e-10, 0.5, 1, 3, 1e3}; and order 1 and 2 for (loc, scale) = (0, 1e150), "
        "(0, 1e-150), (0, 1e200), whose second moment overflows, (1, 1e-200), (-1e150, 1e150)"
    ),
    grid=_norm_moment_grid,
    mpmath_fn=_mp_norm_moment,
    scipy_name="scipy.stats.norm.moment",
    scipy_fn=lambda order, loc, scale: float(st.norm.moment(int(order), loc=loc, scale=scale)),
)

T_MOMENT = Spec(
    name="t_moment",
    description=(
        "Raw moment E[X^n] of Student's t distribution with df degrees of freedom, location loc "
        "and scale scale"
    ),
    inputs=("order", "df", "loc", "scale"),
    tolerance=1e-13,
    tolerance_reason=(
        "As for norm_moment, with the variance scale^2 df / (df - 2); df - 2 is exact near 2 "
        "(Sterbenz's lemma) and rounded once elsewhere. SciPy's worst error is 2.3e-16"
    ),
    grid_description=(
        "order 1, 2, 3 x df in {0.5, 1, 1.5, 2, 2 + 2^-51, 2.5, 3, 3 + 2^-51, 3.5, 5, 10, 30, 1e3, "
        "1e10, 1e20, inf} x (loc, scale) in {(0, 1), (1, 2), (-10, 0.5)}; and order 2 for df in "
        "{2.5, 5, 1e10, 1e20} with loc 0, scale 1e150 and 1e-150. For df <= order the moment is "
        "infinite or undefined (tagged pole)"
    ),
    grid=_t_moment_grid,
    mpmath_fn=_mp_t_moment,
    scipy_name="scipy.stats.t.moment",
    scipy_fn=lambda order, df, loc, scale: float(st.t.moment(int(order), df, loc=loc, scale=scale)),
    input_tags=_t_moment_tags,
)

NORM_INTERVAL = Spec(
    name="norm_interval",
    description=(
        "Central interval of the normal distribution with mean loc and sd scale that holds the "
        "probability `confidence`: the quantiles at (1 - c) / 2 and (1 + c) / 2"
    ),
    inputs=("confidence", "loc", "scale"),
    outputs=("lower", "upper"),
    tolerance=1e-13,
    tolerance_reason=(
        "Two quantiles, each good to a few 2^-53 (norm_ppf), at levels rounded to doubles, then "
        "loc + scale z: norm_interval_rounding_bound adds these up. Near a limit of 0 the sum "
        "cancels. The largest bound on this grid is 2.1e-14 (c = 1 - 1e-6, loc 10, scale 2, lower "
        "limit 0.22); 1e-13, as for norm_ppf, is above it (tested). SciPy's worst error is 1.2e-14"
    ),
    grid_description=(
        "c in {0, 1e-10, 1e-5, 0.01, 0.1, 0.25, 0.5, 0.6827, 0.8, 0.9, 0.95, 0.99, 0.999, 1 - 1e-6, "
        "1 - 1e-10, 1 - 1e-15, 1}, the values next to 0 and 1 rounded to a multiple of 2^-52 so that "
        "both levels are exact doubles, x (loc, scale) in {(0, 1), (10, 2), (-3, 0.5), (1, 1e-3), "
        "(1e6, 1), (0, 1e-200), (0, 1e200)}; c = 1 is tagged pole (the whole line)"
    ),
    grid=_norm_interval_grid,
    mpmath_fn=_mp_norm_interval,
    scipy_name="scipy.stats.norm.interval",
    scipy_fn=_sc_norm_interval,
    input_tags=_norm_interval_tags,
)

T_INTERVAL = Spec(
    name="t_interval",
    description=(
        "Central interval of Student's t distribution (df degrees of freedom, location loc, scale "
        "scale) that holds the probability `confidence`: the quantiles at (1 - c) / 2 and "
        "(1 + c) / 2, a confidence interval for a mean when scale is its standard error"
    ),
    inputs=("confidence", "df", "loc", "scale"),
    outputs=("lower", "upper"),
    tolerance=2e-13,
    tolerance_reason=(
        "As for norm_interval, with t quantiles, which t_ppf allows 2e-13: "
        "t_interval_rounding_bound adds up the levels' rounding, the quantile's and the sum's. The "
        "largest bound on this grid is 1.2e-13 (c = 0.999, df = 1, loc 0, where rounding c to the "
        "level 0.0005 counts most); 2e-13, as for t_ppf, is above it (tested). SciPy fails 2 points, 7.5e-12 and "
        "2.2e-12 off at c = 1e-5 for df = 1 and 5"
    ),
    grid_description=(
        "c in {0, 1e-5, 0.1, 0.5, 0.6827, 0.9, 0.95, 0.99, 0.999, 1 - 1e-6, 1 - 1e-15, 1}, the "
        "values next to 0 and 1 rounded to a multiple of 2^-52 so that both levels are exact "
        "doubles, x df in {1, 2.5, 5, 30, 1e3, 1e6} x (loc, scale) in {(0, 1), (10, 2), (1e6, 1)}; "
        "c = 1 is tagged pole (the whole line)"
    ),
    grid=_t_interval_grid,
    mpmath_fn=_mp_t_interval,
    scipy_name="scipy.stats.t.interval",
    scipy_fn=_sc_t_interval,
    input_tags=_t_interval_tags,
)

_MVN_INPUTS = ("x", "mean", "cov", "repeats")

MULTIVARIATE_NORMAL_LOGPDF = Spec(
    name="multivariate_normal_logpdf",
    description=(
        "Log-density of the multivariate normal distribution at x: -(d log 2 pi + log det Sigma + "
        "(x - mu)' Sigma^-1 (x - mu)) / 2. The covariance matrix is block diagonal: `repeats` "
        "copies of the block cov (row by row), with x and mean repeated as well"
    ),
    inputs=_MVN_INPUTS,
    tolerance=1e-13,
    tolerance_reason=(
        "A careful method (Cholesky factor, one triangular solve, the sum of the logarithms of "
        "the diagonal) is off by the backward errors of the factor and the solve (Higham 2002) times "
        "their effect on the result: mvn_rounding_bound. The largest bound on this grid is "
        "1.8e-14 (10 dense dimensions); 1e-13, the usual tolerance, is above it (tested, "
        "also with a plain double evaluation). Neither the number of dimensions nor the scale of the "
        "covariance costs digits, as the logarithm of the determinant is summed, not the "
        "determinant formed. SciPy's worst error is 5.4e-16 where it gives a value; it "
        "refuses the 6 points with variances 1e-12 and 1, or 1e-20 and 1e20, as singular"
    ),
    grid_description=(
        "blocks: variance 1 and 0.25; (1, 0.5; 0.5, 2); correlation -0.9; 0.5^|i-j| and I + u u' "
        "(u_i = 1 + ((7919 i) mod 1000 - 500) / 1000) in 3, 5 and 10 dimensions, with mean 0 and 10; "
        "standard deviations 1e-6 and 1 with correlation 0.5, and variances 1e-20 and 1e20, with "
        "mean 0; each at x_i = mean + t sd_i w_i, w_i = ((5601 i + 17) mod 997 - 498) / 1000, t = 0, "
        "1, 30. Many dimensions at t = 0 and 1: variance 1 (50, 100), 1e-4 (10, 50, 100), 100 (50, "
        "150), the block (1, 0.5; 0.5, 2) 50 times; variance 1 in 400 at t = 1. That block times "
        "1e-200, 1e-40, 1e40, 1e200, once and 5 times, at t = 1. A covariance that is not positive "
        "definite, (1, 1; 1, 1), (1, 2; 2, 1), (0), (-1), has no density (tagged pole)"
    ),
    grid=_mvn_grid,
    mpmath_fn=_mp_mvn_logpdf,
    scipy_name="scipy.stats.multivariate_normal.logpdf",
    scipy_fn=_sc_mvn_logpdf,
    input_tags=_mvn_tags,
)

MULTIVARIATE_NORMAL_LOGPDF_NEAR = Spec(
    name="multivariate_normal_logpdf_near",
    description=(
        "Log-density of the multivariate normal distribution, as multivariate_normal_logpdf, for "
        "variables with correlations next to 1"
    ),
    inputs=_MVN_INPUTS,
    tolerance=2e-10,
    tolerance_reason=(
        "As for multivariate_normal_logpdf. Rounding in the Cholesky factor acts like a relative "
        "change of 2^-53 in the covariances, which moves 1 - r = e, and with it the determinant, by "
        "about 2^-53 / e. The largest value of mvn_rounding_bound on this grid is 1.5e-10 (e = 1e-6, 6 "
        "dimensions); 2e-10 is the smallest round value above it (tested, also with a plain "
        "double evaluation). A dataset of its own, so that this limit does not loosen the other's. "
        "SciPy's worst error is 7.9e-11"
    ),
    grid_description=(
        "variances a_i^2 and covariances a_i a_j (1 - e), e = 1e-5 and 1e-6, for 2 to 6 dimensions "
        "with a_i = 1 and a = (1, 2, 0.5, 3, 0.25, 1.5); mean 0, x = 0 and x = a"
    ),
    grid=_mvn_near_grid,
    mpmath_fn=_mp_mvn_logpdf,
    scipy_name="scipy.stats.multivariate_normal.logpdf",
    scipy_fn=_sc_mvn_logpdf,
    input_tags=_mvn_tags,
)


# --- gammaln and gammasgn --------------------------------------------------

# Near the zeros of log|Gamma| at 1 and 2: x - 1 and x - 2 are exact there.
_GAMMALN_NEAR_ZEROS = (1e-5, 1e-10, 1e-15)
# The overflow edge: log Gamma(x) exceeds the largest double above about 2.55e305.
_GAMMALN_HUGE = (1e305, 2e305, 2.5e305, 2.6e305, 1e306, 1e307, 1e308, 1.7976931348623157e308)
# Large negative non-integers (exact doubles), reached through the reflection formula.
_GAMMALN_NEGATIVE = (-100.5, -1000.25, -10000.5, -1000000.5, -999999999999999.5)
# Next to the poles at -1 to -4, on both sides (Milestone 5, part 56): sin(pi x) is tiny
# there, so the reflection formula needs x reduced exactly; Gamma(x) > 0 on half of them.
_GAMMALN_NEAR_POLES = (1e-5, 1e-10)


def _gammaln_grid() -> list[tuple[float]]:
    # The gamma grid (x = -30..180 step 0.25 and +-10^-k), plus decades up to
    # 1e300, the overflow edge, points next to the zeros at 1 and 2, large
    # negative non-integers, and points next to the poles at -1 to -4.
    points = {x for (x,) in _gamma_grid()}
    points.update(_decades())
    points.update(_GAMMALN_HUGE)
    points.update(_GAMMALN_NEGATIVE)
    for zero in (1.0, 2.0):
        for d in _GAMMALN_NEAR_ZEROS:
            points.update((zero + d, zero - d))
    for pole in (-1.0, -2.0, -3.0, -4.0):
        for d in _GAMMALN_NEAR_POLES:
            points.update((pole + d, pole - d))
    return [(x,) for x in sorted(points)]


def _mp_gammaln(x: mpmath.mpf) -> mpmath.mpf:
    # log|Gamma(x)|; mpmath's loggamma is complex for negative x, with this
    # real part.
    return mpmath.re(mpmath.loggamma(x))


def gammaln_reflection_amplification(x: float) -> mpmath.mpf:
    """For x < 0: (|log(pi / |sin(pi x)|)| + |log Gamma(1 - x)|) / |log|Gamma(x)||.

    The reflection formula log|Gamma(x)| = log(pi / |sin(pi x)|) - log Gamma(1 - x)
    subtracts two terms; rounding each to a double costs this many times 2^-53
    relative to the result. It is large only near the zeros of log|Gamma|.
    """
    x = mpmath.mpf(x)
    t1 = mpmath.log(mpmath.pi / abs(mpmath.sinpi(x)))
    t2 = mpmath.loggamma(1 - x)
    return (abs(t1) + abs(t2)) / abs(_mp_gammaln(x))


GAMMALN = Spec(
    name="gammaln",
    description="Logarithm of the absolute value of the gamma function, log|gamma(x)|, for real x",
    inputs=("x",),
    tolerance=2e-13,
    tolerance_reason=(
        "For x > 0 the value is well conditioned once x - 1 and x - 2 are formed exactly "
        "(Sterbenz's lemma near the zeros at 1 and 2, where careful implementations such as "
        "fdlibm and Boost expand in x - 1 and x - 2; taking log(gamma(x)) there instead loses "
        "everything), and Stirling's series for large x costs a few ulps. For x < 0 the "
        "reflection formula log(pi / |sin(pi x)|) - log Gamma(1 - x) subtracts two terms; "
        "rounding them costs (|term 1| + |term 2|) / |result| times 2^-53, at most 664 on this "
        "grid (x = -2.75, near the zero at -2.7477), so up to 7.4e-14 is unavoidable. 2e-13 "
        "allows 2.7x that and matches the quantile tolerances. SciPy's worst error is 1.8e-15 "
        "except at 8 of the 12 points next to 1 and 2, where it loses digits as log(gamma(x)) "
        "would: 1.5e-12 at 1 +- 1e-5, up to 8.0e-7 at 1 +- 1e-10 and 2 - 1e-10, and 29% at "
        "the double nearest 2 - 1e-15 (the series DLMF 5.7.3 confirms mpmath)"
    ),
    grid_description=(
        "x = -30..180 step 0.25 (poles at 0, -1, ..., -30) and +-10^k for k = -300..-10 step "
        "10 (the gamma grid), plus 10^k for k = 0..300 step 10, x = 1e305, 2e305, 2.5e305, "
        "2.6e305, 1e306, 1e307, 1e308 and the largest double (log Gamma overflows above about "
        "2.55e305), 1 +- d and 2 +- d for d in {1e-5, 1e-10, 1e-15} (rounded to doubles), "
        "x = -100.5, -1000.25, -10000.5, -1000000.5, -999999999999999.5, and -n +- d for "
        "n = 1..4 and d in {1e-5, 1e-10} (rounded to doubles)"
    ),
    grid=_gammaln_grid,
    mpmath_fn=_mp_gammaln,
    scipy_name="scipy.special.gammaln",
    scipy_fn=sc.gammaln,
    input_tags=_gamma_tags,
)


def _gammasgn_grid() -> list[tuple[float]]:
    # The poles are left out: log|Gamma| is +inf there, and the conventions
    # accept an infinity of either sign at a pole, so no sign is wrong there.
    return [(x,) for (x,) in _gammaln_grid() if not _gamma_tags(x)]


def _mp_gammasgn(x: mpmath.mpf) -> mpmath.mpf:
    return mpmath.sign(mpmath.gamma(x))


GAMMASGN = Spec(
    name="gammasgn",
    description="Sign of the gamma function (+1 or -1) for real x, as returned with log|gamma(x)|",
    inputs=("x",),
    tolerance=0.0,
    tolerance_reason=(
        "The sign is exactly +1 or -1 at every input of the grid, so only the exact value is "
        "right. For x < 0 it is (-1)^ceil(-x), for x > 0 it is +1"
    ),
    grid_description=(
        "the gammaln grid without its poles (0, -1, ..., -30), where gamma has no sign and the "
        "conventions accept an infinity of either sign"
    ),
    grid=_gammasgn_grid,
    mpmath_fn=_mp_gammasgn,
    scipy_name="scipy.special.gammasgn",
    scipy_fn=sc.gammasgn,
)


# --- gammainc_large --------------------------------------------------------

# Shapes around and above 1e8; for 1e8 and 1e9 also the bulk x = a + k sqrt(a)
# (exact for a = 1e8; x - a is exact for every point by Sterbenz's lemma).
_GAMMAINC_LARGE_A = (1e8, 1e9, 1e10, 1e15, 1e20)
_GAMMAINC_LARGE_BULK_A = (1e8, 1e9)
_GAMMAINC_LARGE_K = (-30, -10, -3, -1, 0, 1, 3, 10, 30)


def _gammainc_large_grid() -> list[tuple[float, float]]:
    points = set()
    for a in _GAMMAINC_LARGE_A:
        points.update((a, x) for x in (1e8, 2e8, a / 2, 0.9 * a, 1.1 * a, 2 * a, 1e300))
    for a in _GAMMAINC_LARGE_BULK_A:
        points.update((a, a + k * math.sqrt(a)) for k in _GAMMAINC_LARGE_K)
    return sorted(points)


GAMMAINC_LARGE = Spec(
    name="gammainc_large",
    description=("Regularized lower incomplete gamma function P(a, x) for large shapes a >= 1e8"),
    inputs=("a", "x"),
    tolerance=5e-13,
    tolerance_reason=(
        "The function and method of gammainc and gamma_cdf, with their tolerance (tightened "
        "from 1e-12 by the owner on 2026-12-11, docs/tolerance-proposal.md). The condition "
        "number |x f(x) / P| grows like k sqrt(a) at x = a + k sqrt(a) (9.5e5 at a = 1e9, "
        "k = -30), so a method that rounds x / a would lose about 1e-10; one that forms x - a "
        "exactly (Sterbenz's lemma) and expands in (x - a) / a (Temme, DLMF 8.12; Boost) loses "
        "about k^2 2^-53 (1e-13 at k = 30). Far from the bulk P rounds to 0 or 1. SciPy's worst "
        "error is 2.7e-15 except in the lower tail at x = a - 10 sqrt(a) and a - 30 sqrt(a): "
        "13% and 0.24% off at a = 1e8, 53% and 15% off at a = 1e9 (P about 7e-24 and 2e-198; "
        "numerical integration confirms mpmath)"
    ),
    grid_description=(
        "a in {1e8, 1e9, 1e10, 1e15, 1e20} x x in {1e8, 2e8, a/2, 0.9a, 1.1a, 2a, 1e300}, plus "
        "x = a + k sqrt(a) for a in {1e8, 1e9} and k in {-30, -10, -3, -1, 0, 1, 3, 10, 30}"
    ),
    grid=_gammainc_large_grid,
    mpmath_fn=_mp_gamma_cdf,
    scipy_name="scipy.special.gammainc",
    scipy_fn=sc.gammainc,
)

# --- digamma and trigamma ---------------------------------------------------

# The positive zero of digamma, x0 = 1.46163214496836234126...: the double
# nearest it, and x0 +- d for d in _DIGAMMA_NEAR_ROOT (rounded to doubles).
_DIGAMMA_ROOT = 1.4616321449683623
_DIGAMMA_NEAR_ROOT = (1e-5, 1e-10)


def _polygamma_grid() -> list[tuple[float]]:
    # The gamma grid (x = -30..180 step 0.25 and +-10^-k), plus decades up to
    # 1e300, the gammaln grid's huge values and large negative non-integers.
    points = {x for (x,) in _gamma_grid()}
    points.update(_decades())
    points.update(_GAMMALN_HUGE)
    points.update(_GAMMALN_NEGATIVE)
    return [(x,) for x in sorted(points)]


def _digamma_grid() -> list[tuple[float]]:
    points = {x for (x,) in _polygamma_grid()}
    points.add(_DIGAMMA_ROOT)
    for d in _DIGAMMA_NEAR_ROOT:
        points.update((_DIGAMMA_ROOT + d, _DIGAMMA_ROOT - d))
    return [(x,) for x in sorted(points)]


def digamma_reflection_amplification(x: float) -> mpmath.mpf:
    """For x < 0: (|psi(1 - x)| + |pi cot(pi x)|) / |psi(x)|.

    The reflection formula psi(x) = psi(1 - x) - pi cot(pi x) subtracts two
    terms; rounding each to a double costs this many times 2^-53 relative to
    the result. It is large only near the zeros of psi.
    """
    x = mpmath.mpf(x)
    t1 = mpmath.digamma(1 - x)
    t2 = mpmath.pi * mpmath.cospi(x) / mpmath.sinpi(x)
    return (abs(t1) + abs(t2)) / abs(mpmath.digamma(x))


DIGAMMA = Spec(
    name="digamma",
    description="Digamma function psi(x) = gamma'(x) / gamma(x) for real x",
    inputs=("x",),
    tolerance=4e-13,
    tolerance_reason=(
        "For x > 0 the value is well conditioned except next to the zero x0 = 1.4616..., where "
        "careful implementations (Boost, SciPy) expand in x - x0 with x0 held to extra "
        "precision, so the exact input still gives a result to a few ulps; the grid has the "
        "double nearest x0 and x0 +- 1e-5, 1e-10 to test this. For x < 0 the reflection formula "
        "psi(1 - x) - pi cot(pi x) subtracts two terms; rounding them costs (|term 1| + "
        "|term 2|) / |result| times 2^-53, at most 1313 on this grid (x = -22.75, near a zero "
        "at -22.7502), so up to 1.5e-13 is unavoidable. 4e-13 allows 2.7x that, as for "
        "gammaln. SciPy's worst error is 2.8e-13, at that point; elsewhere 2.2e-14"
    ),
    grid_description=(
        "x = -30..180 step 0.25 (poles at 0, -1, ..., -30) and +-10^k for k = -300..-10 step "
        "10 (the gamma grid), plus 10^k for k = 0..300 step 10, x = 1e305, 2e305, 2.5e305, "
        "2.6e305, 1e306, 1e307, 1e308 and the largest double, x = -100.5, -1000.25, -10000.5, "
        "-1000000.5, -999999999999999.5, and next to the positive zero x0 = 1.46163...: the "
        "double nearest x0 and x0 +- d for d in {1e-5, 1e-10} (rounded to doubles)"
    ),
    grid=_digamma_grid,
    mpmath_fn=mpmath.digamma,
    scipy_name="scipy.special.digamma",
    scipy_fn=sc.digamma,
    input_tags=_gamma_tags,
)


def _trigamma_grid() -> list[tuple[float]]:
    # SciPy's polygamma(1, x) sums one term per unit step up from negative x
    # (0.05 s at x = -1e6), so at x = -999999999999999.5 it does not return;
    # every point needs a SciPy value, so that one point is left out.
    return [(x,) for (x,) in _polygamma_grid() if x != -999999999999999.5]


def _mp_trigamma(x: mpmath.mpf) -> mpmath.mpf:
    # mpmath.psi(1, x) recurs one step at a time up from negative x (5 s at
    # x = -1e6, endless at -1e15), so negative x uses the reflection formula
    # psi'(x) = pi^2 / sin^2(pi x) - psi'(1 - x) (derivative of DLMF 5.5.4).
    if x < 0:
        return mpmath.pi**2 / mpmath.sinpi(x) ** 2 - mpmath.psi(1, 1 - x)
    return mpmath.psi(1, x)


def _sc_trigamma(x: float) -> float:
    return sc.polygamma(1, x)


TRIGAMMA = Spec(
    name="trigamma",
    description="Trigamma function psi'(x), the derivative of digamma, for real x",
    inputs=("x",),
    tolerance=1e-13,
    tolerance_reason=(
        "Trigamma is positive and has no zeros. For x > 0 the recurrence and the asymptotic "
        "series add terms of one sign. For x < 0 the reflection formula pi^2 / sin^2(pi x) - "
        "psi'(1 - x) subtracts at most psi'(1) = pi^2 / 6 from at least pi^2, so rounding is "
        "amplified at most 1.4 times, provided sin(pi x) is formed from the exact input (as "
        "sinpi does). 1e-13 is the tolerance of the other well-conditioned functions"
    ),
    grid_description=(
        "the digamma grid without the points next to its zero and without x = "
        "-999999999999999.5, where SciPy's polygamma(1, x) does not return (it sums one term "
        "per unit step from x up)"
    ),
    grid=_trigamma_grid,
    mpmath_fn=_mp_trigamma,
    scipy_name="scipy.special.polygamma(1, x)",
    scipy_fn=_sc_trigamma,
    input_tags=_gamma_tags,
)

# Polygamma psi^(n)(x) for n >= 2 (digamma and trigamma have their own
# datasets), x > 0. The orders run up to 300 and cross 171, where n! leaves
# the double range; the x values cross the windows where psi^(n)(x) is a
# normal number but n! zeta(n + 1, x) has a factor outside the double range
# (draft finding 141): x up to 1e17 for n = 20, the thousands for n = 100.
_POLYGAMMA_N = [
    2,
    3,
    4,
    5,
    6,
    8,
    10,
    15,
    20,
    30,
    50,
    75,
    100,
    125,
    150,
    170,
    171,
    172,
    200,
    250,
    300,
]
_POLYGAMMA_X = [
    0.0,
    5e-324,
    1e-300,
    1e-150,
    1e-100,
    1e-50,
    1e-20,
    1e-10,
    1e-5,
    1e-3,
    1e-2,
    0.1,
    0.25,
    0.5,
    0.75,
    1.0,
    1.25,
    1.5,
    2.0,
    2.5,
    3.0,
    4.0,
    5.0,
    6.0,
    7.5,
    10.0,
    11.0,
    15.0,
    20.0,
    30.0,
    50.0,
    79.0,
    100.0,
    140.0,
    200.0,
    500.0,
    1e3,
    1.8e3,
    2e3,
    4.5e3,
    5e3,
    7175.0,
    1e4,
    3e4,
    5.6e4,
    1e5,
    1e6,
    2.2e6,
    1e7,
    5e7,
    1e8,
    1e10,
    1e12,
    1e15,
    1.4e16,
    5e16,
    1e17,
    1e20,
    2e31,
    1e50,
    1e100,
    1e200,
    1e300,
    1.7976931348623157e308,
]


def _polygamma_order_grid() -> list[tuple[float, float]]:
    return [(float(n), x) for n in _POLYGAMMA_N for x in _POLYGAMMA_X]


def _polygamma_tags(n: float, x: float) -> list[str]:
    # The grid has x >= 0; psi^(n) has a pole at x = 0 (DLMF 5.15.1).
    return [POLE] if x == 0 else []


def _mp_polygamma(n: mpmath.mpf, x: mpmath.mpf) -> mpmath.mpf:
    # mpmath.polygamma (recurrence up to a large argument, then the asymptotic
    # series); tested against an independent route of the same kind written
    # out in reference/tests and against (-1)^(n+1) n! zeta(n + 1, x) where
    # that route is stable.
    return mpmath.polygamma(int(n), x)


def _sc_polygamma(n: float, x: float) -> float:
    return float(sc.polygamma(int(n), x))


POLYGAMMA = Spec(
    name="polygamma",
    description="Polygamma function psi^(n)(x), the n-th derivative of digamma, for n >= 2 and x >= 0",
    inputs=("n", "x"),
    tolerance=1e-13,
    tolerance_reason=(
        "For x > 0, psi^(n)(x) = (-1)^(n+1) n! sum over k >= 0 of 1/(x + k)^(n+1) (DLMF 5.15.1) "
        "has terms of one sign, so the recurrence and the asymptotic series add without "
        "cancellation. The condition number |x psi^(n+1)(x) / psi^(n)(x)| is at most n + 1 "
        "(each term's ratio x (n+1) / (x + k) is), so rounding an intermediate argument "
        "such as x + k costs at most (n + 1) 2^-53, 3.4e-14 at n = 300, the largest order "
        "on the grid. 1e-13 is the tolerance of the other well-conditioned functions and "
        "allows that loss and a few rounding errors more"
    ),
    grid_description=(
        "every pair of n in {2, 3, 4, 5, 6, 8, 10, 15, 20, 30, 50, 75, 100, 125, 150, 170, "
        "171, 172, 200, 250, 300} and x in {0 (a pole), 5e-324, 1e-300, 1e-150, 1e-100, 1e-50, "
        "1e-20, 1e-10, 1e-5, 0.001, 0.01, 0.1, 0.25, 0.5, 0.75, 1, 1.25, 1.5, 2, 2.5, 3, 4, "
        "5, 6, 7.5, 10, 11, 15, 20, 30, 50, 79, 100, 140, 200, 500, 1e3, 1.8e3, 2e3, 4.5e3, "
        "5e3, 7175, 1e4, 3e4, 5.6e4, 1e5, 1e6, 2.2e6, 1e7, 5e7, 1e8, 1e10, 1e12, 1e15, "
        "1.4e16, 5e16, 1e17, 1e20, 2e31, 1e50, 1e100, 1e200, 1e300, the largest double}"
    ),
    grid=_polygamma_order_grid,
    mpmath_fn=_mp_polygamma,
    scipy_name="scipy.special.polygamma",
    scipy_fn=_sc_polygamma,
    input_tags=_polygamma_tags,
)

# Arrays: peak finding (roadmap step 3; rule C and the shared array rules in
# docs/conventions.md). The outputs are peak positions, compared exactly, and
# the peaks' prominences, judged element by element with a scale. Every
# decision is made exactly on the double inputs (comparisons of doubles, and
# differences of doubles as exact fractions); mpmath only forms the
# prominences, which are differences of two doubles.


def _option(v: float) -> float | None:
    """A peak condition: NaN in the data means that the condition is not set."""
    return None if math.isnan(v) else v


def _local_maxima(x: list[float]) -> list[int]:
    """SciPy's definition of a peak (scipy.signal.find_peaks): a sample whose two
    direct neighbours are smaller; for a flat peak (a run of equal samples whose
    neighbours on both sides are smaller) the middle sample, rounded down for an
    even run. A run touching either end is not a peak. Left to right, as in
    SciPy's `_local_maxima_1d` (BSD-3-Clause)."""
    peaks = []
    i, i_max = 1, len(x) - 1
    while i < i_max:
        if x[i - 1] < x[i]:
            ahead = i + 1
            while ahead < i_max and x[ahead] == x[i]:
                ahead += 1
            if x[ahead] < x[i]:
                peaks.append((i + ahead - 1) // 2)
                i = ahead
        i += 1
    return peaks


def _prominence_base(x: list[float], peak: int) -> float:
    """The base of a peak's prominence (SciPy's peak_prominences, wlen None): on
    each side, the lowest sample before the signal first rises above the peak (or
    the end); the base is the higher of the two lowest samples."""
    lowest = []
    for step in (-1, 1):
        low, i = x[peak], peak
        while 0 <= i < len(x) and x[i] <= x[peak]:
            low = min(low, x[i])
            i += step
        lowest.append(low)
    return max(lowest)


def _peak_differences(x: list[float], peak: int) -> list[tuple[Fraction, float]]:
    """The two vertical distances of `threshold` (to the samples just left and
    right of the peak's index, as SciPy's _select_by_peak_threshold), exact, each
    with the scale |x_peak| + |x_neighbour| of its one rounded subtraction."""
    return [
        (Fraction(x[peak]) - Fraction(x[q]), abs(x[peak]) + abs(x[q])) for q in (peak - 1, peak + 1)
    ]


def _exact_prominence(x: list[float], peak: int) -> tuple[Fraction, float]:
    """A peak's prominence exactly, with the scale |x_peak| + |base|."""
    base = _prominence_base(x, peak)
    return Fraction(x[peak]) - Fraction(base), abs(x[peak]) + abs(base)


def _select_by_distance(x: list[float], peaks: list[int], distance: float) -> list[int]:
    """SciPy's `distance` (_select_by_peak_distance): from the highest peak down,
    each kept peak removes the peaks closer than ceil(distance) samples. Peaks of
    equal height make the order, and so the answer, depend on the sort, so they
    are not allowed on the grid."""
    heights = [x[p] for p in peaks]
    if len(set(heights)) != len(heights):
        raise ValueError(f"find_peaks grid: equal peak heights with distance: {x}")
    near = math.ceil(distance)
    keep = [True] * len(peaks)
    for j in sorted(range(len(peaks)), key=lambda j: heights[j], reverse=True):
        if keep[j]:
            for k in range(len(peaks)):
                if k != j and abs(peaks[k] - peaks[j]) < near:
                    keep[k] = False
    return [p for p, k in zip(peaks, keep, strict=True) if k]


def _find_peaks_exact(
    x: list[float], height: float, threshold: float, distance: float, prominence: float
) -> list[int]:
    """scipy.signal.find_peaks with lower limits only, decided exactly. The
    conditions apply in SciPy's order: height, threshold, distance, prominence
    (distance before prominence changes the answer)."""
    h, t, d, p = (_option(v) for v in (height, threshold, distance, prominence))
    peaks = _local_maxima(x)
    if h is not None:
        peaks = [k for k in peaks if x[k] >= h]
    if t is not None:
        peaks = [
            k for k in peaks if all(diff >= Fraction(t) for diff, _ in _peak_differences(x, k))
        ]
    if d is not None:
        peaks = _select_by_distance(x, peaks, d)
    if p is not None:
        peaks = [k for k in peaks if _exact_prominence(x, k)[0] >= Fraction(p)]
    return peaks


def _floats(v) -> list[float]:
    return [float(e) for e in v]  # the inputs are doubles


def _mp_find_peaks(x: list, height, threshold, distance, prominence):
    xs = _floats(x)
    peaks = _find_peaks_exact(xs, *_floats((height, threshold, distance, prominence)))
    proms = [mpmath.mpf(xs[k]) - mpmath.mpf(_prominence_base(xs, k)) for k in peaks]
    return peaks, proms


def _find_peaks_scales(
    x: tuple, height: float, threshold: float, distance: float, prominence: float
):
    xs = list(x)
    peaks = _find_peaks_exact(xs, height, threshold, distance, prominence)
    return {"prominences": [_exact_prominence(xs, k)[1] for k in peaks]}


def _near(value: Fraction, limit: float, scale: float) -> bool:
    """A double evaluation of `value` (one rounded subtraction, error at most
    2^-53 scale) can fall on the other side of `limit`: value is not a double
    itself and lies within 2^-52 scale of limit."""
    return (
        Fraction(float(value)) != value and abs(value - Fraction(limit)) <= Fraction(scale) / 2**52
    )


def _find_peaks_tags(x: tuple, height: float, threshold: float, distance: float, prominence: float):
    """NEAR_THRESHOLD when a threshold or prominence decision about any local
    maximum is within rounding of its limit (docs/conventions.md, arrays)."""
    xs = list(x)
    t, p = _option(threshold), _option(prominence)
    for k in _local_maxima(xs):
        quantities = []
        if t is not None:
            quantities += [(q, s, t) for q, s in _peak_differences(xs, k)]
        if p is not None:
            quantities.append((*_exact_prominence(xs, k), p))
        if any(_near(q, limit, s) for q, s, limit in quantities):
            return [NEAR_THRESHOLD]
    return []


def _sc_find_peaks(
    x: list[float], height: float, threshold: float, distance: float, prominence: float
):
    h, t, d, p = (_option(v) for v in (height, threshold, distance, prominence))
    a = np.array(x, dtype=float)
    peaks, props = sg.find_peaks(a, height=h, threshold=t, distance=d, prominence=p)
    proms = props["prominences"] if p is not None else sg.peak_prominences(a, peaks)[0]
    return list(peaks), list(proms)


def _series(n: int, mult: int, add: int, mod: int, den: int, shift: int = 0) -> tuple[float, ...]:
    """((mult i + add) mod mod - shift) / den for i < n: exact integers divided by a
    whole number, each correctly rounded (no platform functions)."""
    return tuple(((mult * i + add) % mod - shift) / den for i in range(n))


# Distinct binary fractions; distinct decimals (rounded); small integers with
# many ties (plateaus and steps).
_PEAKS_DISTINCT = _series(24, 7919, 0, 1009, 8)
_PEAKS_DECIMAL = _series(26, 104729, 17, 997, 1000, 500)
_PEAKS_TIES = tuple(float(((7919 * i) % 13) % 4) for i in range(24))
_PEAKS_TIES2 = tuple(float(((31 * i + 3) % 7) % 3) for i in range(20))
# The cases of draft finding 093 (step down, plateau at the edge, even plateau,
# distance with prominence, threshold on a plateau).
_PEAKS_093 = (
    (0.0, 5.0, 3.0, 3.0, 1.0),
    (5.0, 5.0, 4.0, 6.0, 2.0),
    (0.0, 2.0, 2.0, 0.0),
    (0.0, 11.0, 9.5, 9.5, 9.5, 10.0, 0.0, 8.0, 0.0),
    (0.0, 3.0, 3.0, 3.0, 0.0),
)
_PEAKS_SHORT = (
    (),
    (1.0,),
    (1.0, 2.0),
    (1.0, 2.0, 1.0),
    (2.0, 2.0, 2.0),
    (-5.0, -1.0, -3.0, -2.0, -4.0),
)


def _find_peaks_grid() -> list[tuple]:
    nan = math.nan
    none = (nan, nan, nan, nan)
    tiny = 2.0**-60
    big = (0.0, 1e300, -1e300, 5e299, 1e-300, 7e299, 0.0)
    sub = (0.0, 3e-320, 1e-320, 2e-320, 0.0)
    offset = tuple(1e8 + v for v in _PEAKS_DECIMAL)
    cases = [(x, *none) for x in (*_PEAKS_SHORT, _PEAKS_DISTINCT, _PEAKS_DECIMAL, big, sub, offset)]
    cases += [(x, *none) for x in (_PEAKS_TIES, _PEAKS_TIES2, *_PEAKS_093)]
    cases += [
        (_PEAKS_DISTINCT, 500.0, nan, nan, nan),
        (_PEAKS_DISTINCT, nan, 50.0, nan, nan),
        (_PEAKS_DISTINCT, nan, nan, 3.0, nan),
        (_PEAKS_DISTINCT, nan, nan, nan, 300.0),
        (_PEAKS_DISTINCT, 200.0, 10.0, 2.0, 100.0),
        (_PEAKS_DECIMAL, nan, nan, 4.0, nan),
        (_PEAKS_DECIMAL, nan, nan, nan, 0.3),
        (_PEAKS_DECIMAL, -0.2, 0.05, 2.5, 0.1),
        (offset, nan, nan, nan, 0.3),
        (big, nan, nan, 2.0, 1e299),
        (_PEAKS_TIES, 2.0, nan, nan, nan),
        (_PEAKS_TIES, nan, 1.0, nan, nan),
        (_PEAKS_TIES, nan, nan, nan, 1.0),
        (_PEAKS_TIES2, nan, nan, nan, 1.0),
        (_PEAKS_093[3], nan, nan, 3.0, 1.0),
        (_PEAKS_093[4], nan, 0.5, nan, nan),
        # Within rounding of the limit: tagged near-threshold, not judged.
        ((0.0, 1.0, tiny), nan, 1.0, nan, nan),
        ((tiny, 1.0, tiny), nan, nan, nan, 1.0),
    ]
    return cases


FIND_PEAKS = Spec(
    name="find_peaks",
    description=(
        "Peaks of a sampled signal x (scipy.signal.find_peaks): samples whose two neighbours "
        "are smaller, the middle (rounded down) of a flat run whose neighbours are smaller, "
        "never at either end; then the lower limits height (x_peak >= height), threshold (both "
        "x_peak - x_(peak-1) and x_peak - x_(peak+1) >= threshold), distance (from the highest "
        "peak down, a kept peak removes peaks closer than ceil(distance) samples) and "
        "prominence (>= prominence), in that order; NaN means no limit. Outputs: the peak "
        "positions (exact) and their prominences: the peak's height minus its base, the higher "
        "of the lowest samples on each side before the signal rises above the peak "
        "(scipy.signal.peak_prominences, wlen None)"
    ),
    inputs=("x", "height", "threshold", "distance", "prominence"),
    outputs=("peaks", "prominences"),
    exact_outputs=("peaks",),
    scale_formulas=(
        (
            "prominences",
            (
                "|x_peak| + |base|: the prominence is one subtraction of two samples, so a "
                "sound double evaluation is off by at most 2^-53 times this (tested)"
            ),
        ),
    ),
    scale_fn=_find_peaks_scales,
    tolerance=1e-13,
    tolerance_reason=(
        "For the prominences under rule C (|v - r| <= T max(|r|, s)); the peak positions are "
        "exact. A prominence is the difference of two samples, rounded once (error at most "
        "2^-53 s), so 1e-13, the tolerance used where the conditioning is about 1, leaves a "
        "careful method a margin of 900. SciPy is exact on this grid"
    ),
    grid_description=(
        "Short and edge cases (length 0 to 3, a constant, negatives); 24 distinct binary "
        "fractions ((7919 i) mod 1009) / 8; 26 decimals ((104729 i + 17) mod 997 - 500) / "
        "1000, also on an offset of 1e8; magnitudes near 1e300 and subnormals; small whole "
        "numbers with plateaus and steps (((7919 i) mod 13) mod 4 and ((31 i + 3) mod 7) mod "
        "3); the five cases of draft finding 093; each limit alone and combined; two points "
        "within rounding of a threshold or prominence limit (tagged near-threshold). Distance "
        "is used only where the candidate peaks' heights differ (equal heights make SciPy's "
        "answer depend on its sort)"
    ),
    grid=_find_peaks_grid,
    mpmath_fn=_mp_find_peaks,
    scipy_name="scipy.signal.find_peaks (prominences from peak_prominences when no limit)",
    scipy_fn=_sc_find_peaks,
    input_tags=_find_peaks_tags,
)


def _argrelmax_exact(x: list[float]) -> list[int]:
    """scipy.signal.argrelmax with order 1 (mode "clip"): x_i > x_(i-1) and
    x_i > x_(i+1), strictly; the end samples are compared with themselves, so they
    never qualify; any comparison with NaN is false."""
    return [i for i in range(1, len(x) - 1) if x[i] > x[i - 1] and x[i] > x[i + 1]]


def _mp_argrelmax(x: list):
    return _argrelmax_exact(_floats(x))


def _sc_argrelmax(x: list[float]):
    return list(sg.argrelmax(np.array(x, dtype=float), order=1)[0])


def _argrelmax_grid() -> list[tuple]:
    nan, inf = math.nan, math.inf
    nonfinite = (
        (nan, 0.0, 1.0, 0.0),
        (inf, 0.0, 1.0, 0.0),
        (-inf, 0.0, 1.0, 0.0),
        (nan, 0.0, 1.0, 0.0, 2.0, 1.0),
        (0.0, nan, 1.0, 0.0),
        (0.0, 1.0, nan, 0.0),
        (0.0, 1.0, 0.0, nan),
        (0.0, inf, 0.0),
        (0.0, inf, inf, 0.0),
        (0.0, -inf, 1.0, 0.0),
        (1.0, 2.0, 1.0, -inf),
        (nan, nan, nan),
    )
    arrays = (
        *_PEAKS_SHORT,
        _PEAKS_DISTINCT,
        _PEAKS_DECIMAL,
        _PEAKS_TIES,
        _PEAKS_TIES2,
        *_PEAKS_093,
    )
    return [(x,) for x in (*arrays, *nonfinite)]


ARGRELMAX = Spec(
    name="argrelmax",
    description=(
        "Relative maxima of x with order 1 (scipy.signal.argrelmax, mode clip): the indices i "
        "with x_i > x_(i-1) and x_i > x_(i+1); the end samples never qualify, and a comparison "
        "with NaN is false. Output: the indices (exact)"
    ),
    inputs=("x",),
    outputs=("indices",),
    exact_outputs=("indices",),
    tolerance=1e-13,
    tolerance_reason="Unused: the only output is exact (indices decided by exact comparisons)",
    grid_description=(
        "The find_peaks arrays (short cases, distinct binary fractions and decimals, whole "
        "numbers with plateaus and steps, draft finding 093's cases) and 12 arrays with NaN, "
        "+inf or -inf first, inside, last, as a plateau or everywhere"
    ),
    grid=_argrelmax_grid,
    mpmath_fn=_mp_argrelmax,
    scipy_name="scipy.signal.argrelmax (order 1)",
    scipy_fn=_sc_argrelmax,
)


# Arrays: window functions (roadmap step 3; rule C in docs/conventions.md).
# Each window is SciPy's defining formula (scipy.signal.windows, BSD-3-Clause,
# read for the definitions only) evaluated in mpmath on exact rational sample
# positions. A symmetric window of length L has samples n = 0 .. L - 1 at the
# position x = 2 n / (L - 1) - 1 in [-1, 1]; the periodic window of length M is
# the symmetric window of length M + 1 without its last sample (SciPy's
# definition of sym=False). A window of length 1 is [1] (SciPy's, NumPy's and
# MATLAB's rule: the formulas divide by L - 1 = 0) and of length 0 is [].
#
# The scale s_i of an element is the sum of the absolute values of the terms
# of its formula plus, for each quantity that double precision cannot form
# exactly (an angle such as pi x, the Kaiser window's Bessel argument), that
# quantity times the partial derivative of the element by it: a sound
# evaluation rounds each term and each such quantity once or a few times, so
# it errs by a small multiple of 2^-53 s_i (tested). The rational windows
# (boxcar, bartlett, triang, parzen) are rational numbers in n and L that
# double arithmetic forms within a few ulps, so their scale is |w| (the scalar
# rule).

_WINDOWS = (
    "barthann",
    "bartlett",
    "blackman",
    "blackmanharris",
    "bohman",
    "boxcar",
    "cosine",
    "exponential",
    "flattop",
    "gaussian",
    "hamming",
    "hann",
    "kaiser",
    "lanczos",
    "nuttall",
    "parzen",
    "triang",
    "tukey",
)

# The cosine-sum windows: w = sum_k a_k cos(k pi x) (SciPy's general_cosine,
# whose angle runs from -pi to pi), with SciPy's decimal coefficients.
_COSINE_SUMS = {
    "hann": ("0.5", "0.5"),
    "hamming": ("0.54", "0.46"),
    "blackman": ("0.42", "0.5", "0.08"),
    "nuttall": ("0.3635819", "0.4891775", "0.1365995", "0.0106411"),
    "blackmanharris": ("0.35875", "0.48829", "0.14128", "0.01168"),
    "flattop": ("0.21557895", "0.41663158", "0.277263158", "0.083578947", "0.006947368"),
}

# The parameters scirs2-signal's get_window fixes (window/mod.rs), as the
# doubles it passes; SciPy gets the same doubles: kaiser beta, gaussian std,
# tukey alpha, exponential tau (centre at the middle).
_KAISER_BETA = 8.6
_GAUSSIAN_STD = 1.0
_TUKEY_ALPHA = 0.5
_EXPONENTIAL_TAU = 2.0


def _mp(q: Fraction) -> mpmath.mpf:
    return mpmath.mpf(q.numerator) / q.denominator


def _cosine_terms(coeffs: list[Fraction], args: list[Fraction]) -> tuple[mpmath.mpf, list]:
    """sum_k c_k cos(pi q_k) with its terms. A term whose cosine is rational
    (q_k a whole or half number: +-1 or 0) is summed exactly, so a window
    value that is exactly 0 (an end of hann, blackman or barthann) comes out
    exactly 0 at every precision."""
    exact, rest, terms = Fraction(0), [], []
    for c, q in zip(coeffs, args, strict=True):
        if q.denominator == 1:
            term = c * (1 if q.numerator % 2 == 0 else -1)
            exact += term
            terms.append(_mp(term))
        elif q.denominator == 2:
            terms.append(mpmath.mpf(0))
        else:
            t = _mp(c) * mpmath.cospi(_mp(q))
            rest.append(t)
            terms.append(t)
    return _mp(exact) + mpmath.fsum(rest), terms


def _window_sample(name: str, length: int, n: int) -> tuple[mpmath.mpf, mpmath.mpf]:
    """Sample n of the symmetric window `name` of length >= 2, with its scale,
    at the working precision."""
    x = Fraction(2 * n, length - 1) - 1  # exact position in [-1, 1]
    d = min(n, length - 1 - n)  # samples to the nearer end
    pi = mpmath.pi
    mx = mpmath.mpf(x.numerator) / x.denominator
    if name in _COSINE_SUMS:
        a = [Fraction(c) for c in _COSINE_SUMS[name]]
        value, terms = _cosine_terms(a, [k * x for k in range(len(a))])
        theta = pi * mx
        slope = theta * mpmath.fsum(-k * _mp(a[k]) * mpmath.sinpi(k * mx) for k in range(len(a)))
        return value, mpmath.fsum(abs(t) for t in terms) + abs(slope)
    if name == "boxcar":
        return mpmath.mpf(1), mpmath.mpf(1)
    if name in ("bartlett", "triang", "parzen"):
        if name == "bartlett":
            w = 1 - abs(x)
        elif name == "triang":
            w = Fraction(2 * d + 1, length) if length % 2 == 0 else Fraction(2 * d + 2, length + 1)
        else:
            a = abs(Fraction(2 * n - (length - 1), 2)) / Fraction(length, 2)
            inner = abs(Fraction(2 * n - (length - 1), 2)) <= Fraction(length - 1, 4)
            w = 1 - 6 * a**2 + 6 * a**3 if inner else 2 * (1 - a) ** 3
        v = mpmath.mpf(w.numerator) / w.denominator
        return v, abs(v)
    if name == "bohman":
        ax = abs(mx)
        theta = pi * ax
        terms = [(1 - ax) * mpmath.cospi(ax), mpmath.sinpi(ax) / pi]
        slope = theta * (mpmath.cospi(ax) / pi - (1 - ax) * mpmath.sinpi(ax))
        return mpmath.fsum(terms), mpmath.fsum(abs(t) for t in terms) + abs(slope)
    if name == "barthann":
        f = abs(Fraction(n, length - 1) - Fraction(1, 2))
        mf = mpmath.mpf(f.numerator) / f.denominator
        theta = 2 * pi * mf
        c0, c1, c2 = Fraction("0.62"), Fraction("0.48"), Fraction("0.38")
        value, terms = _cosine_terms([c0 - c1 * f, c2], [Fraction(0), 2 * f])
        terms = [_mp(c0), -_mp(c1 * f), *terms[1:]]
        slope = theta * _mp(c2) * mpmath.sinpi(2 * mf)
        return value, mpmath.fsum(abs(t) for t in terms) + abs(slope)
    if name == "cosine":
        q = mpmath.mpf(2 * n + 1) / (2 * length)
        theta = pi * q
        v = mpmath.sinpi(q)
        return v, abs(v) + abs(theta * mpmath.cospi(q))
    if name == "lanczos":
        if x == 0:
            return mpmath.mpf(1), mpmath.mpf(1)
        theta = pi * mx
        v = mpmath.sinpi(mx) / theta
        return v, abs(v) + abs(mpmath.cospi(mx) - v)
    if name == "tukey":
        alpha = Fraction(_TUKEY_ALPHA)
        if 2 * d >= alpha * (length - 1):
            return mpmath.mpf(1), mpmath.mpf(1)
        q = Fraction(2 * d) / (alpha * (length - 1)) - 1
        mq = mpmath.mpf(q.numerator) / q.denominator
        phi = pi * mq
        terms = [mpmath.mpf(1) / 2, mpmath.cospi(mq) / 2]
        slope = phi * mpmath.sinpi(mq) / 2
        return mpmath.fsum(terms), mpmath.fsum(abs(t) for t in terms) + abs(slope)
    if name in ("gaussian", "exponential"):
        u = Fraction(2 * n - (length - 1), 2)  # offset from the centre
        if name == "gaussian":
            z = u * u / (2 * Fraction(_GAUSSIAN_STD) ** 2)
        else:
            z = abs(u) / Fraction(_EXPONENTIAL_TAU)
        v = mpmath.exp(-mpmath.mpf(z.numerator) / z.denominator)
        # The exponent is a double for these parameters (checked), so the
        # only rounding is the exponential's own.
        if Fraction(float(z)) != z:
            raise ValueError(f"{name}({length}): exponent {z} is not a double")
        return v, abs(v)
    if name == "kaiser":
        beta = mpmath.mpf(_KAISER_BETA)
        q = 1 - x * x  # exact
        t = beta * mpmath.sqrt(mpmath.mpf(q.numerator) / q.denominator)
        v = mpmath.besseli(0, t) / mpmath.besseli(0, beta)
        return v, abs(v) * (1 + t * mpmath.besseli(1, t) / mpmath.besseli(0, t))
    raise ValueError(f"unknown window {name}")


def _window(name: str, m: int, periodic: bool) -> list[tuple[mpmath.mpf, mpmath.mpf]]:
    """The window as (value, scale) pairs."""
    if m == 0:
        return []
    if m == 1:
        if periodic:
            # SciPy returns [1] (its length guard comes before the periodic
            # extension); the definition gives the first sample of the
            # symmetric window of length 2 (0 for hann). The two disagree, so
            # the grid leaves this point out.
            raise ValueError(f"{name}: periodic window of length 1 is not on the grid")
        return [(mpmath.mpf(1), mpmath.mpf(1))]
    length = m + 1 if periodic else m
    return [_window_sample(name, length, n) for n in range(m)]


def _window_args(window, m, periodic) -> tuple[str, int, bool]:
    code, length = int(window), int(m)
    if code != window or length != m or periodic not in (0, 1):
        raise ValueError(f"get_window: bad inputs {window}, {m}, {periodic}")
    return _WINDOWS[code], length, bool(periodic)


def _mp_get_window(window, m, periodic):
    return [v for v, _ in _window(*_window_args(window, m, periodic))]


def _get_window_scales(window: float, m: float, periodic: float):
    with mpmath.workdps(30):
        return {"w": [float(s) for _, s in _window(*_window_args(window, m, periodic))]}


def _scipy_window_arg(name: str):
    """SciPy's get_window argument for the parameters above."""
    if name == "kaiser":
        return ("kaiser", _KAISER_BETA)
    if name == "gaussian":
        return ("gaussian", _GAUSSIAN_STD)
    if name == "tukey":
        return ("tukey", _TUKEY_ALPHA)
    if name == "exponential":
        return ("exponential", None, _EXPONENTIAL_TAU)
    return name


def _sc_get_window(window: float, m: float, periodic: float):
    name, length, per = _window_args(window, m, periodic)
    return list(sg.get_window(_scipy_window_arg(name), length, fftbins=per))


def _get_window_grid() -> list[tuple]:
    sym = (1, 2, 3, 4, 5, 6, 7, 8, 9, 16, 17, 32, 33, 64)
    cases = []
    for code in range(len(_WINDOWS)):
        cases += [(float(code), float(m), 0.0) for m in sym]
        cases += [(float(code), float(m), 1.0) for m in sym if m > 1]
    return cases


_WINDOW_SCALE = (
    "the sum of the absolute values of the terms of the window's formula, plus each quantity "
    "double precision cannot form exactly (the angle pi x, 2 pi |n/(L-1) - 1/2| or "
    "pi (n + 1/2)/L, the Kaiser argument t = beta sqrt(1 - x^2)) times the element's partial "
    "derivative by it; |w| for the rational windows (boxcar, bartlett, triang, parzen) and "
    "for gaussian and exponential, whose exponents are doubles here. A sound double "
    "evaluation errs by a small multiple of 2^-53 times this (tested)"
)

GET_WINDOW = Spec(
    name="get_window",
    description=(
        "Window function by name (scipy.signal.get_window(window, M, fftbins=periodic)). Input "
        "window is a code: 0 barthann, 1 bartlett, 2 blackman, 3 blackmanharris, 4 bohman, "
        "5 boxcar, 6 cosine, 7 exponential (tau 2, centre at the middle), 8 flattop, "
        "9 gaussian (std 1), 10 hamming, 11 hann, 12 kaiser (beta = the double 8.6), "
        "13 lanczos, 14 nuttall, 15 parzen, 16 triang, 17 tukey (alpha 0.5); these are the "
        "parameters scirs2-signal's get_window fixes. M is the length; periodic 1 gives the "
        "symmetric window of length M + 1 without its last sample, 0 the symmetric window, "
        "whose sample n lies at x = 2 n / (M - 1) - 1. Each window is SciPy's defining formula "
        "(scipy.signal.windows); a window of length 1 is [1]. Output: the window w"
    ),
    inputs=("window", "m", "periodic"),
    outputs=("w",),
    scale_formulas=(("w", _WINDOW_SCALE),),
    scale_fn=_get_window_scales,
    tolerance=1e-13,
    tolerance_reason=(
        "Under rule C (|v - r| <= T max(|r|, s)): with the scale, a sound double evaluation "
        "is off by a few 2^-53 (tested for every length up to 300, both symmetries: SciPy "
        "within 2^-48 max(|r|, s) on the transcendental windows, worst 14.5 2^-53 for kaiser "
        "at length 300; a careful evaluation of the rational windows within 2^-48 |r|), so "
        "1e-13, the tolerance used where the conditioning is about 1, leaves a margin of more "
        "than 25. SciPy's rational windows subtract 1 - a and lose up to about L ulps (96 "
        "2^-53 on this grid), still inside"
    ),
    grid_description=(
        "Every window code; symmetric lengths 1 to 9, 16, 17, 32, 33 and 64, periodic lengths "
        "2 to 9, 16, 17, 32, 33 and 64 (odd and even, short and long). Length 0 is left out "
        "(SciPy's get_window refuses it, and so does the crate). The periodic window of length "
        "1 is left out: SciPy returns [1], while its definition (the symmetric window of "
        "length 2 without the last sample) gives that window's end value (0 for hann), so the "
        "answer is a convention"
    ),
    grid=_get_window_grid,
    mpmath_fn=_mp_get_window,
    scipy_name="scipy.signal.get_window (parameterised windows as tuples)",
    scipy_fn=_sc_get_window,
)


def _hann_args(m, sym) -> tuple[int, bool]:
    length = int(m)
    if length != m or sym not in (0, 1):
        raise ValueError(f"hann: bad inputs {m}, {sym}")
    return length, bool(sym)


def _mp_hann(m, sym):
    length, symmetric = _hann_args(m, sym)
    return [v for v, _ in _window("hann", length, not symmetric)]


def _hann_scales(m: float, sym: float):
    length, symmetric = _hann_args(m, sym)
    with mpmath.workdps(30):
        return {"w": [float(s) for _, s in _window("hann", length, not symmetric)]}


def _sc_hann(m: float, sym: float):
    length, symmetric = _hann_args(m, sym)
    return list(sg.windows.hann(length, sym=symmetric))


def _hann_grid() -> list[tuple]:
    lengths = (0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 16, 17, 32, 33, 64, 65, 100, 101, 256, 257)
    cases = [(float(m), 1.0) for m in lengths]
    cases += [(float(m), 0.0) for m in lengths if m != 1]
    return cases


HANN = Spec(
    name="hann",
    description=(
        "Hann window (scipy.signal.windows.hann(M, sym)): for sym 1, sample n of M is "
        "w = 1/2 + cos(pi x)/2 with x = 2 n / (M - 1) - 1, that is sin^2(pi n / (M - 1)); "
        "for sym 0 (periodic), the symmetric window of length M + 1 without its last sample. "
        "A window of length 1 is [1], of length 0 is []. Output: the window w"
    ),
    inputs=("m", "sym"),
    outputs=("w",),
    scale_formulas=(
        (
            "w",
            (
                "1/2 + |cos(pi x)|/2 + |pi x sin(pi x)|/2: the two terms of the formula and the "
                "angle pi x, which double precision cannot form exactly, times the derivative "
                "by it; a sound double evaluation errs by a small multiple of 2^-53 times this "
                "(tested)"
            ),
        ),
    ),
    scale_fn=_hann_scales,
    tolerance=1e-13,
    tolerance_reason=(
        "As for get_window: with the scale a sound double evaluation is off by a few 2^-53 "
        "(tested: SciPy within 2^-48 max(|r|, s) up to length 300, worst 3.1 2^-53), so 1e-13 "
        "leaves a margin of more than 25"
    ),
    grid_description=(
        "Lengths 0 to 9, 16, 17, 32, 33, 64, 65, 100, 101, 256 and 257, symmetric and "
        "periodic. The periodic window of length 1 is left out: SciPy returns [1], the "
        "definition gives 0 (the end of the symmetric window of length 2), so the answer is "
        "a convention"
    ),
    grid=_hann_grid,
    mpmath_fn=_mp_hann,
    scipy_name="scipy.signal.windows.hann",
    scipy_fn=_sc_hann,
)


# Hilbert transform (scipy.signal.hilbert): the analytic signal z = x + i H(x) of a
# real signal x of length n, defined through the DFT: the spectrum's positive
# frequencies doubled, its negative ones removed, the DC bin (and for even n the
# Nyquist bin) kept, then the inverse DFT. Its real part is x exactly. Its imaginary
# part H(x) is the circular convolution of x with the discrete Hilbert kernel
#   g_m = (2/n) sum_{k=1}^{ceil(n/2)-1} sin(2 pi k m / n),
# which Lagrange's sum of sines puts in closed form:
#   odd n:  g_m = cot(pi m / (2 n)) / n for odd m, -tan(pi m / (2 n)) / n for even m;
#   even n: g_m = 2 cot(pi m / n) / n for odd m, exactly 0 for even m;
# and g_0 = 0, g_(n-m) = -g_m. So
#   H_j = sum_{m=1}^{floor((n-1)/2)} g_m (x_(j-m) - x_(j+m))   (indices mod n),
# where every difference of two doubles is exact: an exact zero (a constant signal,
# the alternating signal at even n) stays an exact zero at every precision. The
# direct DFT route of finding 091 tests this in reference/tests/test_functions.py.


def _hilbert_kernel(n: int) -> list:
    """g_1, ..., g_floor((n-1)/2) of the discrete Hilbert kernel (see above)."""
    g = []
    for m in range(1, (n - 1) // 2 + 1):
        if n % 2:
            a = mpmath.mpf(m) / (2 * n)
            if m % 2:
                g.append(mpmath.cospi(a) / mpmath.sinpi(a) / n)
            else:
                g.append(-mpmath.sinpi(a) / mpmath.cospi(a) / n)
        elif m % 2:
            a = mpmath.mpf(m) / n
            g.append(2 * mpmath.cospi(a) / mpmath.sinpi(a) / n)
        else:
            g.append(mpmath.mpf(0))
    return g


def _mp_hilbert(x: list) -> list:
    n = len(x)
    if n == 0:
        raise ValueError("hilbert: empty signal")
    g = _hilbert_kernel(n)
    out = []
    for j in range(n):
        h = mpmath.fsum(
            gm * (x[(j - m) % n] - x[(j + m) % n]) for m, gm in enumerate(g, start=1) if gm
        )
        out.append(mpmath.mpc(x[j], h))
    return out


def _sc_hilbert(x: list[float]):
    return list(sg.hilbert(np.array(x, dtype=float)))


def _hilbert_scales(x: tuple[float, ...]):
    # sum |x_k| in exact rational arithmetic, rounded once.
    total = float(sum(Fraction(v) for v in map(abs, x)))
    return {"z": [total] * len(x)}


_HILBERT_LENGTHS = (*range(1, 18), 32, 33, 64)


def _hilbert_signals(n: int) -> list[tuple[float, ...]]:
    """The signals of length n on the grid, in a fixed order."""
    decimals = tuple(((104729 * k + 17) % 997 - 500) / 1000 for k in range(n))
    return [
        tuple(1.0 if k == 0 else 0.0 for k in range(n)),  # impulse
        tuple(float(k + 1) for k in range(n)),  # ramp
        tuple(float((-1) ** k) for k in range(n)),  # alternating
        tuple(1.0 for _ in range(n)),  # constant
        tuple(float((7919 * k) % 19 - 9) for k in range(n)),  # whole numbers
        decimals,
        tuple(v * 2.0**996 for v in decimals),  # near 1e300 (exact scaling)
        tuple(v * 2.0**-1000 for v in decimals),  # near 1e-303 (exact scaling)
    ]


def _hilbert_grid() -> list[tuple]:
    seen, grid = set(), []
    for n in _HILBERT_LENGTHS:
        for x in _hilbert_signals(n):
            if x not in seen:
                seen.add(x)
                grid.append((x,))
    return grid


HILBERT = Spec(
    name="hilbert",
    description=(
        "Analytic signal of a real signal x of length n (scipy.signal.hilbert, N = n): the "
        "DFT of x with its positive frequencies doubled, its negative frequencies set to 0 "
        "and the DC bin (and, for even n, the Nyquist bin n/2) kept, then the inverse DFT. "
        "Output: the complex analytic signal z (real part x, imaginary part the discrete "
        "Hilbert transform), stored as real and imaginary parts in turn. mpmath route: the "
        "circular convolution with the closed-form discrete Hilbert kernel (odd n: "
        "cot(pi m/(2n))/n for odd m, -tan(pi m/(2n))/n for even m; even n: 2 cot(pi m/n)/n "
        "for odd m, 0 for even m), on exact differences of the inputs"
    ),
    inputs=("x",),
    outputs=("z",),
    scale_formulas=(
        (
            "z",
            (
                "sum_k |x_k| for every element: each element of the DFT and of its inverse "
                "is a sum of all the inputs with weights of modulus at most 1, so a sound "
                "double evaluation (an FFT) errs by a small multiple of 2^-53 times this, "
                "also where z_j is small or 0 (tested)"
            ),
        ),
    ),
    scale_fn=_hilbert_scales,
    complex_outputs=("z",),
    tolerance=1e-13,
    tolerance_reason=(
        "Under rule C with the complex modulus (|v - r| <= T max(|r|, s)): with the scale, "
        "SciPy's FFT evaluation is within 2^-48 max(|r|, s) on the grid and on random signals "
        "of every length from 1 to 40 and lengths up to 300, also with a large offset (tested; "
        "worst 2.0 2^-53), so 1e-13, the tolerance used where the conditioning is about 1, "
        "leaves a margin of more than 25 against the tested bound"
    ),
    grid_description=(
        "Lengths 1 to 17, 32, 33 and 64 (odd, even, powers of two and not); at each length "
        "an impulse at 0, the ramp 1..n, the alternating signal (-1)^k, a constant 1, whole "
        "numbers ((7919 k) mod 19) - 9, decimals ((104729 k + 17) mod 997 - 500) / 1000, and "
        "those decimals times 2^996 (near 1e300) and times 2^-1000 (near 1e-303); signals that "
        "coincide at lengths 1 and 2 appear once. Length 0 is left out (SciPy and the crate "
        "refuse it)"
    ),
    grid=_hilbert_grid,
    mpmath_fn=_mp_hilbert,
    scipy_name="scipy.signal.hilbert",
    scipy_fn=_sc_hilbert,
)


# Spectral estimates and detrending (roadmap step 3, part 83; rule C in
# docs/conventions.md). The references are exact where the arithmetic is
# rational: detrend is a rational function of its inputs and is computed in
# exact fractions; a spectrum's terms are summed exactly wherever the window
# value and the complex exponential are both rational (a boxcar window at the
# DC or Nyquist bin, a sample that the detrended signal makes exactly 0), and
# in mpmath otherwise, so an exact zero (the DC bin of a mean-removed signal
# with a boxcar window) stays an exact zero at every precision.

_DETREND_TYPES = ("constant", "linear")


def _detrend_exact(x: list[Fraction], kind: str) -> list[Fraction]:
    """scipy.signal.detrend(x, type=kind) in exact arithmetic: x minus its mean
    ("constant"), or minus its least-squares line in the sample index
    ("linear"). The line passes through the centroid (tbar, xbar) with slope
    sum (t - tbar)(x_t - xbar) / sum (t - tbar)^2; for one sample every line
    through the point is a least-squares line and the residual is 0."""
    n = len(x)
    if n == 0:
        raise ValueError("detrend: empty signal")
    mean = sum(x, Fraction(0)) / n
    if kind == "constant" or n == 1:
        return [v - mean for v in x]
    if kind != "linear":
        raise ValueError(f"detrend: unknown type {kind}")
    tbar = Fraction(n - 1, 2)
    sxx = sum(((t - tbar) ** 2 for t in range(n)), Fraction(0))
    slope = sum(((t - tbar) * (v - mean) for t, v in enumerate(x)), Fraction(0)) / sxx
    return [v - mean - slope * (t - tbar) for t, v in enumerate(x)]


def _detrend_args(x, kind) -> tuple[list[Fraction], str]:
    code = int(kind)
    if code != kind or code not in (0, 1):
        raise ValueError(f"detrend: bad type code {kind}")
    return [Fraction(float(v)) for v in x], _DETREND_TYPES[code]


def _mp_detrend(x: list, kind):
    return [_mp(v) for v in _detrend_exact(*_detrend_args(x, kind))]


def _sc_detrend(x: list[float], kind: float):
    _, name = _detrend_args(x, kind)
    return list(sg.detrend(np.array(x, dtype=float), type=name))


def _detrend_scale_values(x: list[Fraction], kind: str) -> list[Fraction]:
    """Rule C's scale for detrend, exactly: s_i = |x_i| + mean |x| for
    "constant"; "linear" adds |t_i - tbar| sum_k |t_k - tbar| |x_k| / Sxx, the
    size of the fitted slope's contribution (with Sxx = sum (t - tbar)^2)."""
    n = len(x)
    mean_abs = sum((abs(v) for v in x), Fraction(0)) / n
    base = [abs(v) + mean_abs for v in x]
    if kind == "constant" or n == 1:
        return base
    tbar = Fraction(n - 1, 2)
    sxx = sum(((t - tbar) ** 2 for t in range(n)), Fraction(0))
    lever = sum((abs(t - tbar) * abs(v) for t, v in enumerate(x)), Fraction(0)) / sxx
    return [b + abs(t - tbar) * lever for t, b in enumerate(base)]


def _detrend_scales(x: tuple[float, ...], kind: float):
    return {"y": [float(s) for s in _detrend_scale_values(*_detrend_args(x, kind))]}


_SIGNAL_LENGTHS = (*range(1, 10), 16, 17, 32, 33, 64)


def _decimals(n: int) -> tuple[float, ...]:
    """Decimals in [-0.5, 0.496], the same pattern as the hilbert grid."""
    return tuple(((104729 * k + 17) % 997 - 500) / 1000 for k in range(n))


def _detrend_signals(n: int) -> list[tuple[float, ...]]:
    """The detrend grid's signals of length n, in a fixed order."""
    dec = _decimals(n)
    return [
        tuple(1.0 if k == 0 else 0.0 for k in range(n)),  # impulse
        tuple(float(k + 1) for k in range(n)),  # ramp (a line: linear leaves exact 0)
        tuple(float((-1) ** k) for k in range(n)),  # alternating
        tuple(1.0 for _ in range(n)),  # constant
        tuple(float((7919 * k) % 19 - 9) for k in range(n)),  # whole numbers
        dec,
        tuple(1e8 + v for v in dec),  # offset 1e8 (inputs rounded once)
        # Finding 127's shape, short: offset 1e12, a slow ramp and decimal noise.
        tuple(1e12 + 1e-3 * k + 1e-2 * v for k, v in enumerate(dec)),
        tuple(v * 2.0**996 for v in dec),  # near 1e300 (exact scaling)
        tuple(v * 2.0**-1000 for v in dec),  # near 1e-303 (exact scaling)
    ]


def _detrend_grid() -> list[tuple]:
    seen, grid = set(), []
    for n in _SIGNAL_LENGTHS:
        for x in _detrend_signals(n):
            for code in (0.0, 1.0):
                if (x, code) not in seen:
                    seen.add((x, code))
                    grid.append((x, code))
    return grid


DETREND = Spec(
    name="detrend",
    description=(
        "Remove a constant or a linear trend from a signal x of length n "
        "(scipy.signal.detrend(x, type)). Input type is a code: 0 constant (x minus its mean), "
        "1 linear (x minus its least-squares line in the sample index t = 0 .. n - 1, the line "
        "through (tbar, mean) with slope sum (t - tbar)(x_t - mean) / sum (t - tbar)^2; for "
        "n = 1 the residual is 0). Computed in exact fractions. Output: the detrended signal y"
    ),
    inputs=("x", "type"),
    outputs=("y",),
    scale_formulas=(
        (
            "y",
            (
                "|x_i| + mean_k |x_k| for constant; linear adds |t_i - tbar| sum_k |t_k - tbar| "
                "|x_k| / sum_k (t_k - tbar)^2: the sizes of the sample, of the mean and of the "
                "fitted line's slope term, which a sound double evaluation forms with errors of "
                "a small multiple of 2^-53 times this (tested); where the trend removes almost "
                "everything (a large offset, a near line) y_i is far below the scale"
            ),
        ),
    ),
    scale_fn=_detrend_scales,
    tolerance=1e-13,
    tolerance_reason=(
        "Under rule C (|v - r| <= T max(|r|, s)): with the scale, SciPy's evaluation (pairwise "
        "mean; least squares) is within 2^-48 max(|r|, s) on the grid and on random signals of "
        "lengths 1 to 300, with offsets up to 1e12 (tested), so 1e-13, the tolerance used "
        "where the conditioning is about 1, leaves a margin of more than 25. Finding 127's "
        "allowance (owner, 2026-12-12) is this rule for constant"
    ),
    grid_description=(
        "Lengths 1 to 9, 16, 17, 32, 33 and 64; at each length an impulse at 0, the ramp 1..n, "
        "the alternating signal (-1)^k, a constant 1, whole numbers ((7919 k) mod 19) - 9, "
        "decimals ((104729 k + 17) mod 997 - 500) / 1000, those decimals plus 1e8, 1e12 + "
        "1e-3 k + 1e-2 times the decimals (finding 127's shape), and the decimals times 2^996 "
        "and times 2^-1000; each with type constant and linear; signals that coincide at "
        "lengths 1 and 2 appear once. Length 0 is left out (SciPy and the crate refuse it). "
        "Finding 127's failures need about 1e5 samples or more, too long for a data file"
    ),
    grid=_detrend_grid,
    mpmath_fn=_mp_detrend,
    scipy_name="scipy.signal.detrend",
    scipy_fn=_sc_detrend,
)


# Spectral density. For a real signal y_j (j = 0 .. N - 1, already windowed)
#   X_k = sum_j y_j exp(-2 pi i j k / M)   (M >= N: zero padding),
# and a density bin is c |X_k|^2 / (fs sum_j w_j^2) with fs = 1. A sound double
# evaluation (an FFT) errs in X_k by a small multiple of 2^-53 A with
# A = sum_j s(w_j) (|x_j - m| + M_x), where s(w_j) is the window value's own
# scale (part 81; 1 for boxcar), m the removed mean (0 without detrending) and
# M_x = mean |x| when the mean is removed (the mean's own rounding), else 0.
# Rule C's scale of a bin is c (2 |X_k| + N 2^-53 A) A / sum w^2 (see _U53).

_PSD_WINDOWS = ("boxcar", "hann", "hamming", "blackman", "bartlett", "tukey")


def _window_exact(name: str, n: int, j: int) -> Fraction | None:
    """Sample j of the symmetric window of length n when it is rational (boxcar,
    bartlett, the flat part and ends of tukey, the ends and middle of the cosine
    sums), else None."""
    if name == "boxcar" or n == 1:
        return Fraction(1)
    x = Fraction(2 * j, n - 1) - 1
    if name == "bartlett":
        return 1 - abs(x)
    if name == "tukey":
        d = min(j, n - 1 - j)
        alpha = Fraction(_TUKEY_ALPHA)
        if 2 * d >= alpha * (n - 1):
            return Fraction(1)
        q = Fraction(2 * d) / (alpha * (n - 1)) - 1
        if q.denominator == 1:
            return Fraction(1, 2) + Fraction(1 if q.numerator % 2 == 0 else -1, 2)
        if q.denominator == 2:
            return Fraction(1, 2)
        return None
    if name in _COSINE_SUMS:
        a = [Fraction(c) for c in _COSINE_SUMS[name]]
        total = Fraction(0)
        for k, c in enumerate(a):
            q = k * x
            if q.denominator == 1:
                total += c * (1 if q.numerator % 2 == 0 else -1)
            elif q.denominator != 2:
                return None
        return total
    raise ValueError(f"unknown window {name}")


def _psd_window(name: str, n: int) -> list[tuple[Fraction | None, mpmath.mpf, mpmath.mpf]]:
    """The symmetric window of length n as (exact value or None, value, scale)."""
    pairs = _window(name, n, False)
    return [(_window_exact(name, n, j), v, s) for j, (v, s) in enumerate(pairs)]


def _rational_trig(q: Fraction) -> tuple[Fraction | None, Fraction | None]:
    """cos(pi q) and sin(pi q) when they are rational (q a multiple of 1/2)."""
    if q.denominator == 1:
        return Fraction(1 if q.numerator % 2 == 0 else -1), Fraction(0)
    if q.denominator == 2:
        return Fraction(0), Fraction(1 if (q.numerator - 1) % 4 == 0 else -1)
    return None, None


def _dft_bin(d: list[Fraction], window, k: int, m: int) -> tuple[mpmath.mpf, mpmath.mpf]:
    """Re and Im of X_k = sum_j w_j d_j exp(-2 pi i j k / m), with d_j exact (the
    detrended samples) and window as from _psd_window. Terms whose window value
    and exponential are rational are summed exactly."""
    exact_re, exact_im, re, im = Fraction(0), Fraction(0), [], []
    for j, (dj, (we, wv, _)) in enumerate(zip(d, window, strict=True)):
        if dj == 0 or we == 0:
            continue
        q = Fraction(2 * j * k, m) % 2
        c, s = _rational_trig(q)
        if we is not None and c is not None:
            exact_re += we * dj * c
            exact_im -= we * dj * s
            continue
        y = (_mp(we) if we is not None else wv) * _mp(dj)
        re.append(y * mpmath.cospi(_mp(q)))
        im.append(-y * mpmath.sinpi(_mp(q)))
    return _mp(exact_re) + mpmath.fsum(re), _mp(exact_im) + mpmath.fsum(im)


def _window_power(window) -> mpmath.mpf:
    """sum_j w_j^2, exactly when every value is rational."""
    if all(we is not None for we, _, _ in window):
        return _mp(sum((we * we for we, _, _ in window), Fraction(0)))
    return mpmath.fsum((_mp(we) if we is not None else wv) ** 2 for we, wv, _ in window)


def _periodogram_args(x, window, detrend) -> tuple[list[Fraction], str, bool]:
    code = int(window)
    if code != window or not 0 <= code < len(_PSD_WINDOWS) or detrend not in (0, 1):
        raise ValueError(f"periodogram: bad inputs {window}, {detrend}")
    if len(x) < 2:
        raise ValueError("periodogram: the grid's signals have at least 2 samples")
    return [Fraction(float(v)) for v in x], _PSD_WINDOWS[code], bool(detrend)


# The unit roundoff 2^-53: in the spectral scales the rounding error of a DFT
# value X_k of n terms is taken as n 2^-53 A (A the sum of the terms' sizes),
# which bounds a direct sum and an FFT alike. A bin |X_k|^2 then errs by at
# most (2 |X_k| + n 2^-53 A) n 2^-53 A, and with T = 1e-13 (about 900 times
# 2^-53) the scale (2 |X_k| + n 2^-53 A) A covers that with room to spare;
# where X_k is far above the rounding level, a wrong factor (finding 128's
# halved bin) is not hidden by the scale.
_U53 = mpmath.mpf(2) ** -53


def _periodogram_parts(x, window, detrend):
    """Frequencies, density bins and their rule C scales (one-sided, fs = 1)."""
    xs, name, remove_mean = _periodogram_args(x, window, detrend)
    n = len(xs)
    mean = sum(xs, Fraction(0)) / n if remove_mean else Fraction(0)
    d = [v - mean for v in xs]
    win = _psd_window(name, n)
    power = _window_power(win)
    mean_abs = sum((abs(v) for v in xs), Fraction(0)) / n if remove_mean else Fraction(0)
    size = mpmath.fsum(s * _mp(abs(dj) + mean_abs) for dj, (_, _, s) in zip(d, win, strict=True))
    freqs, psd, scales = [], [], []
    for k in range(n // 2 + 1):
        re, im = _dft_bin(d, win, k, n)
        c = 1 if k == 0 or 2 * k == n else 2
        freqs.append(Fraction(k, n))
        psd.append(c * (re * re + im * im) / power)
        scales.append(c * (2 * mpmath.sqrt(re * re + im * im) + n * _U53 * size) * size / power)
    return freqs, psd, scales


def _mp_periodogram(x: list, window, detrend):
    freqs, psd, _ = _periodogram_parts(x, window, detrend)
    return [_mp(f) for f in freqs], psd


def _periodogram_scales(x: tuple[float, ...], window: float, detrend: float):
    with mpmath.workdps(30):
        freqs, _, scales = _periodogram_parts(x, window, detrend)
        return {"f": [float(f) for f in freqs], "psd": [float(s) for s in scales]}


def _sc_periodogram(x: list[float], window: float, detrend: float):
    _, name, remove_mean = _periodogram_args(x, window, detrend)
    win = sg.get_window(_scipy_window_arg(name), len(x), fftbins=False)
    f, p = sg.periodogram(
        np.array(x, dtype=float),
        fs=1.0,
        window=win,
        detrend="constant" if remove_mean else False,
        return_onesided=True,
        scaling="density",
    )
    return list(f), list(p)


def _periodogram_grid() -> list[tuple]:
    cases = []
    for n in (*range(4, 18), 32, 33, 64):
        dec = _decimals(n)
        impulse = tuple(1.0 if k == 0 else 0.0 for k in range(n))
        ramp = tuple(float(k + 1) for k in range(n))
        whole = tuple(float((7919 * k) % 19 - 9) for k in range(n))
        offset = tuple(1e6 + v for v in dec)
        cases += [(dec, float(code), 1.0) for code in range(len(_PSD_WINDOWS))]
        cases += [
            (dec, 0.0, 0.0),
            (impulse, 0.0, 0.0),
            (impulse, 0.0, 1.0),
            (impulse, 1.0, 1.0),
            (ramp, 0.0, 1.0),
            (ramp, 1.0, 0.0),
            (whole, 0.0, 0.0),
            (whole, 2.0, 1.0),
            (offset, 0.0, 1.0),
        ]
    return cases


_PSD_SCALE = (
    "c (2 |X_k| + n 2^-53 A) A / sum_j w_j^2, with X_k the bin's DFT value, c its one-sided "
    "factor and A = sum_j s(w_j) (|x_j - m| + M): s(w_j) the window value's scale (as in "
    "get_window; 1 for boxcar), m the removed mean (0 without detrending), M = mean |x| when "
    "the mean is removed, else 0. A sound evaluation (an FFT or a direct sum) errs in X_k by "
    "at most about n 2^-53 A, so in the bin by about 2^-53 times the scale (tested)"
)

PERIODOGRAM = Spec(
    name="periodogram",
    description=(
        "One-sided power spectral density of x by the periodogram "
        "(scipy.signal.periodogram(x, fs=1, window=w, detrend, return_onesided=True, "
        "scaling='density')): bin k = 0 .. floor(n/2) is c |X_k|^2 / sum_j w_j^2 with "
        "X_k = sum_j w_j (x_j - m) exp(-2 pi i j k / n), c = 1 at k = 0 and (n even) at "
        "k = n/2, else 2. Input window is a code for a symmetric window of length n "
        "(get_window(..., fftbins=False)): 0 boxcar, 1 hann, 2 hamming, 3 blackman, "
        "4 bartlett, 5 tukey (alpha 0.5); detrend 1 removes the mean m, 0 keeps x (m = 0). "
        "Outputs: the frequencies f_k = k / n and the density psd"
    ),
    inputs=("x", "window", "detrend"),
    outputs=("f", "psd"),
    scale_formulas=(
        ("f", "|f_k| (the scalar rule: k / n rounded once)"),
        ("psd", _PSD_SCALE),
    ),
    scale_fn=_periodogram_scales,
    tolerance=1e-13,
    tolerance_reason=(
        "Under rule C (|v - r| <= T max(|r|, s)): with the scale, SciPy's FFT evaluation is "
        "within 2^-48 max(|r|, s) on the grid and on random signals of lengths 4 to 300 with "
        "every window, with and without the mean removed, also with an offset of 1e6 (tested), "
        "so 1e-13, the tolerance used where the conditioning is about 1, leaves a margin of "
        "more than 25"
    ),
    grid_description=(
        "Lengths 4 to 17, 32, 33 and 64 (odd and even); at each length the decimals "
        "((104729 k + 17) mod 997 - 500) / 1000 with every window and the mean removed, and "
        "with boxcar kept as they are; an impulse at 0 (boxcar kept and mean removed, hann "
        "mean removed), the ramp 1..n (boxcar mean removed, hann kept), whole numbers "
        "((7919 k) mod 19) - 9 (boxcar kept, hamming mean removed) and 1e6 plus the decimals "
        "(boxcar, mean removed). Lengths 1 to 3 are left out: the crate refuses them "
        "(documented: at least 4 samples)"
    ),
    grid=_periodogram_grid,
    mpmath_fn=_mp_periodogram,
    scipy_name="scipy.signal.periodogram (window as the symmetric window's array)",
    scipy_fn=_sc_periodogram,
)


# Welch's method (scipy.signal.welch): the signal is cut into segments of
# nperseg samples, each starting noverlap samples before the previous one ends
# (step d = nperseg - noverlap; floor((n - nperseg) / d) + 1 segments), each
# segment is multiplied by the window and zero-padded to nfft samples, and the
# density is the mean over the segments of |X_k|^2 / sum w^2. The dataset fixes
# the conventions of welch-sde (finding 094; not errors in either): the
# symmetric Hann window, no detrending, the two-sided density (no one-sided
# doubling), and only the bins k = 0 .. nfft/2 - 1 (without the Nyquist bin).


def _welch_args(x, nperseg, noverlap, nfft) -> tuple[list[Fraction], int, int, int]:
    length, overlap, size = int(nperseg), int(noverlap), int(nfft)
    if (length, overlap, size) != (nperseg, noverlap, nfft):
        raise ValueError(f"welch: bad inputs {nperseg}, {noverlap}, {nfft}")
    if not (3 <= length <= len(x) and 0 <= overlap < length <= size and size % 2 == 0):
        raise ValueError(f"welch: bad segment sizes {nperseg}, {noverlap}, {nfft}")
    return [Fraction(float(v)) for v in x], length, overlap, size


def _welch_parts(x, nperseg, noverlap, nfft):
    xs, length, overlap, size = _welch_args(x, nperseg, noverlap, nfft)
    step = length - overlap
    starts = range(0, len(xs) - length + 1, step)
    win = _psd_window("hann", length)
    power = _window_power(win)
    bins = size // 2
    acc = [[] for _ in range(bins)]
    acc_scale = [[] for _ in range(bins)]
    for start in starts:
        seg = xs[start : start + length]
        size_s = mpmath.fsum(s * _mp(abs(v)) for v, (_, _, s) in zip(seg, win, strict=True))
        for k in range(bins):
            re, im = _dft_bin(seg, win, k, size)
            acc[k].append(re * re + im * im)
            acc_scale[k].append(
                (2 * mpmath.sqrt(re * re + im * im) + length * _U53 * size_s) * size_s
            )
    count = len(starts)
    freqs = [Fraction(k, size) for k in range(bins)]
    psd = [mpmath.fsum(a) / (count * power) for a in acc]
    scales = [mpmath.fsum(a) / (count * power) for a in acc_scale]
    return freqs, psd, scales


def _mp_welch(x: list, nperseg, noverlap, nfft):
    freqs, psd, _ = _welch_parts(x, nperseg, noverlap, nfft)
    return [_mp(f) for f in freqs], psd


def _welch_scales(x: tuple[float, ...], nperseg: float, noverlap: float, nfft: float):
    with mpmath.workdps(30):
        freqs, _, scales = _welch_parts(x, nperseg, noverlap, nfft)
        return {"f": [float(f) for f in freqs], "psd": [float(s) for s in scales]}


def _sc_welch(x: list[float], nperseg: float, noverlap: float, nfft: float):
    _, length, overlap, size = _welch_args(x, nperseg, noverlap, nfft)
    f, p = sg.welch(
        np.array(x, dtype=float),
        fs=1.0,
        window=sg.windows.hann(length, sym=True),
        nperseg=length,
        noverlap=overlap,
        nfft=size,
        detrend=False,
        return_onesided=False,
        scaling="density",
        average="mean",
    )
    return list(f[: size // 2]), list(p[: size // 2])


def _round_half_away(q: Fraction) -> int:
    return int(q + Fraction(1, 2)) if q >= 0 else -int(-q + Fraction(1, 2))


def _welch_sde_segments(n: int, k: int, a: float) -> tuple[int, int, int]:
    """(nperseg, noverlap, nfft) that welch-sde 0.1.0's builder chooses for n
    samples, k requested segments and overlap fraction a (src/builder.rs,
    src/welch.rs): l = trunc(n / (k (1 - a) + a)), nfft the next power of two,
    step d = l - round(l a) (half away from zero). Computed both in exact
    arithmetic and as the crate's doubles; the grid uses only points where the
    two agree, so the segments do not hinge on a rounding."""
    fa = Fraction(a)
    exact_l = int(Fraction(n) / (k * (1 - fa) + fa))
    exact_d = exact_l - _round_half_away(exact_l * fa)
    float_l = math.trunc(n / (k * (1.0 - a) + a))
    prod = float_l * a
    float_d = float_l - int(math.floor(prod + 0.5) if prod >= 0 else math.ceil(prod - 0.5))
    if (exact_l, exact_d) != (float_l, float_d):
        raise ValueError(f"welch-sde segments hinge on a rounding at {n}, {k}, {a}")
    m = 1 << (exact_l - 1).bit_length()
    return exact_l, exact_l - exact_d, m


# (n, k, a) for welch-sde's builder: k requested segments, overlap fraction a.
# Finding 094's example (200, 4, 0.1) forms 3 segments and (55, 7, 0.5) forms 8;
# the others form k (four cases), k - 1 (two), k + 1 (two), k + 3 and k + 5.
_WELCH_SDE_CASES = (
    (200, 4, 0.1),
    (55, 7, 0.5),
    (64, 4, 0.5),
    (40, 4, 0.5),
    (50, 3, 0.25),
    (48, 2, 0.0),
    (52, 5, 0.25),
    (46, 5, 0.75),
    (19, 4, 0.5),
    (26, 4, 0.75),
    (23, 7, 0.5),
    (17, 7, 0.75),
)


def _welch_grid() -> list[tuple]:
    cases = []
    for n, k, a in _WELCH_SDE_CASES:
        length, overlap, size = _welch_sde_segments(n, k, a)
        for x in (_decimals(n), tuple(float((7919 * j) % 19 - 9) for j in range(n))):
            cases.append((x, float(length), float(overlap), float(size)))
    return cases


WELCH = Spec(
    name="welch",
    description=(
        "Power spectral density of x by Welch's method (scipy.signal.welch(x, fs=1, "
        "window=hann(nperseg, sym=True), nperseg, noverlap, nfft, detrend=False, "
        "return_onesided=False, scaling='density', average='mean')), bins k = 0 .. nfft/2 - 1: "
        "the segments start every nperseg - noverlap samples (floor((n - nperseg) / (nperseg - "
        "noverlap)) + 1 of them), each is windowed by the symmetric Hann window and zero-padded "
        "to nfft, and bin k is the mean over the segments of |X_k|^2 / sum_j w_j^2. These are "
        "welch-sde's conventions (two-sided, Nyquist bin dropped). Outputs: the frequencies "
        "f_k = k / nfft and the density psd"
    ),
    inputs=("x", "nperseg", "noverlap", "nfft"),
    outputs=("f", "psd"),
    scale_formulas=(
        ("f", "|f_k| (the scalar rule: k / nfft rounded once)"),
        (
            "psd",
            (
                "the mean over the segments of (2 |X_k| + l 2^-53 A) A / sum_j w_j^2 with "
                "l = nperseg and A = sum_j s(w_j) |x_j| over the segment (s(w_j) the Hann "
                "value's scale, as in get_window): a sound evaluation (an FFT or a direct sum "
                "per segment) errs in each X_k by at most about l 2^-53 A, so in the bin by "
                "about 2^-53 times the scale (tested)"
            ),
        ),
    ),
    scale_fn=_welch_scales,
    tolerance=1e-13,
    tolerance_reason=(
        "As for periodogram: with the scale, SciPy's evaluation is within 2^-48 max(|r|, s) on "
        "the grid and on random signals and segment sizes (tested), so 1e-13 leaves a margin "
        "of more than 25"
    ),
    grid_description=(
        "Segment sizes from welch-sde's builder (l = trunc(n / (k (1 - a) + a)), nfft the next "
        "power of two, step l - round(l a)) for (n, k, a) = (200, 4, 0.1), (55, 7, 0.5), "
        "(64, 4, 0.5), (40, 4, 0.5), (50, 3, 0.25), (48, 2, 0), (52, 5, 0.25), (46, 5, 0.75), "
        "(19, 4, 0.5), (26, 4, 0.75), (23, 7, 0.5), (17, 7, 0.75): the segments formed are k, "
        "k - 1, k + 1, k + 3 or k + 5 (finding 094); each with the decimals ((104729 j + 17) mod 997 - 500) / 1000 "
        "and the whole numbers ((7919 j) mod 19) - 9"
    ),
    grid=_welch_grid,
    mpmath_fn=_mp_welch,
    scipy_name="scipy.signal.welch (symmetric Hann, two-sided, first nfft/2 bins)",
    scipy_fn=_sc_welch,
)


# Filter design (roadmap step 3, part 84; rule C in docs/conventions.md): butter,
# iirfilter, cheby2, firwin, tf2zpk, freqz and iirnotch. The references follow
# SciPy's own definitions (scipy/signal/_filter_design.py and _fir_filter_design.py)
# step by step in mpmath, from the exact double inputs: the analog prototype
# (buttap, cheb2ap), the frequency transformation (lp2lp_zpk, lp2hp_zpk, lp2bp_zpk,
# lp2bs_zpk), the bilinear transform (bilinear_zpk, fs = 2, prewarping
# 4 tan(pi Wn / 2)) and the polynomial expansion (zpk2tf, np.poly). Every
# quantity is carried as a _Sized value: its value at the working precision and
# its rounding size, the scale rule C needs.


class _Sized:
    """A value with its rounding size s (rule C's scale; docs/conventions.md).

    The size is the magnitude a double evaluation of the same formula
    sequence (SciPy's) errs relative to: an evaluation errs by a small
    multiple of 2^-53 s. It is |v| where nothing cancels, and grows where
    something does: a sum keeps the sizes of its terms (s(a + b) = s(a) +
    s(b)); a product or quotient carries its operands' excess s - |.| to first
    order (s(ab) = |ab| + |b| x(a) + |a| x(b), x = s - |.|; s(a/b) = |a/b| +
    x(a)/|b| + |a| x(b)/|b|^2; sqrt halves the relative excess); a function
    adds its slope times its argument's whole size (s(f(a)) = |f(a)| +
    |f'(a)| s(a)), because the argument's own rounding moves the result.
    Inputs and constants have s = |v|. Values may be complex (mpc).
    """

    __slots__ = ("s", "v")

    def __init__(self, v, s=None) -> None:
        self.v = v
        self.s = abs(v) if s is None else s

    @staticmethod
    def of(a) -> "_Sized":
        return a if isinstance(a, _Sized) else _Sized(a)

    def excess(self):
        return max(self.s - abs(self.v), mpmath.mpf(0))

    def __add__(self, other) -> "_Sized":
        o = _Sized.of(other)
        return _Sized(self.v + o.v, self.s + o.s)

    __radd__ = __add__

    def __sub__(self, other) -> "_Sized":
        o = _Sized.of(other)
        return _Sized(self.v - o.v, self.s + o.s)

    def __rsub__(self, other) -> "_Sized":
        return _Sized.of(other) - self

    def __neg__(self) -> "_Sized":
        return _Sized(-self.v, self.s)

    def __mul__(self, other) -> "_Sized":
        o = _Sized.of(other)
        v = self.v * o.v
        return _Sized(v, abs(v) + abs(o.v) * self.excess() + abs(self.v) * o.excess())

    __rmul__ = __mul__

    def __truediv__(self, other) -> "_Sized":
        o = _Sized.of(other)
        v = self.v / o.v
        d = abs(o.v)
        return _Sized(v, abs(v) + self.excess() / d + abs(self.v) * o.excess() / d**2)

    def __rtruediv__(self, other) -> "_Sized":
        return _Sized.of(other) / self

    def real(self) -> "_Sized":
        return _Sized(mpmath.mpf(mpmath.re(self.v)), self.s)

    def imag(self) -> "_Sized":
        return _Sized(mpmath.mpf(mpmath.im(self.v)), self.s)

    def apply(self, f, df) -> "_Sized":
        v = f(self.v)
        return _Sized(v, abs(v) + abs(df(self.v)) * self.s)

    def sqrt(self) -> "_Sized":
        v = mpmath.sqrt(self.v)
        if v == 0:
            return _Sized(v, mpmath.sqrt(self.s))
        return _Sized(v, abs(v) + self.excess() / (2 * abs(v)))


def _sz_sin(a: _Sized) -> _Sized:
    return a.apply(mpmath.sin, mpmath.cos)


def _sz_cos(a: _Sized) -> _Sized:
    return a.apply(mpmath.cos, mpmath.sin)


def _sz_tan(a: _Sized) -> _Sized:
    return a.apply(mpmath.tan, lambda t: 1 + mpmath.tan(t) ** 2)


def _sz_expj(a: _Sized) -> _Sized:
    """exp(1j a) for a real a, as NumPy forms it: cos a + 1j sin a."""
    return a.apply(lambda t: mpmath.expj(t), lambda t: 1)


def _sz_pi() -> _Sized:
    return _Sized(+mpmath.pi)


def _sz_prod(xs: list[_Sized]) -> _Sized:
    out = _Sized(mpmath.mpf(1))
    for x in xs:
        out = out * x
    return out


def _sz_poly(roots: list[_Sized]) -> list[_Sized]:
    """np.poly: the coefficients of prod (x - r), highest power first, formed by
    convolving with [1, -r] root by root, as NumPy does."""
    c = [_Sized(mpmath.mpf(1))]
    for r in roots:
        nxt = [*c, _Sized(mpmath.mpf(0))]
        for i in range(1, len(nxt)):
            nxt[i] = nxt[i] - r * c[i - 1]
        c = nxt
    return c


def _sz_real_poly(roots: list[_Sized]) -> list[_Sized]:
    """np.poly of a root set closed under conjugation: the real parts (the
    imaginary parts cancel; checked to the working precision)."""
    c = _sz_poly(roots)
    tiny = mpmath.mpf(10) ** (-mpmath.mp.dps + 8)
    for x in c:
        if abs(mpmath.im(x.v)) > tiny * (1 + x.s):
            raise ValueError("np.poly: roots not closed under conjugation")
    return [x.real() for x in c]


def _sz_buttap(n: int) -> tuple[list, list, _Sized]:
    """scipy.signal.buttap(N): no zeros, poles -exp(1j pi m / (2N)) for
    m = -N+1, -N+3, ..., N-1, gain 1."""
    poles = [-_sz_expj(_sz_pi() * m / (2 * n)) for m in range(-n + 1, n, 2)]
    # The exact angle is rational (m / 2N times pi): evaluate it with cospi/sinpi
    # so that the pole on the real axis (odd N) is exactly -1.
    exact = [
        -mpmath.mpc(mpmath.cospi(mpmath.mpf(m) / (2 * n)), mpmath.sinpi(mpmath.mpf(m) / (2 * n)))
        for m in range(-n + 1, n, 2)
    ]
    poles = [_Sized(e, p.s) for e, p in zip(exact, poles, strict=True)]
    return [], poles, _Sized(mpmath.mpf(1))


def _sz_cheb2ap(n: int, rs) -> tuple[list, list, _Sized]:
    """scipy.signal.cheb2ap(N, rs): stopband edge at 1, rs dB down there."""
    rs = _Sized(mpmath.mpf(rs))
    tenth = _Sized(mpmath.mpf(1) / 10, mpmath.mpf(1) / 10)
    power = (tenth * rs).apply(
        lambda t: mpmath.power(10, t), lambda t: mpmath.log(10) * mpmath.power(10, t)
    )
    de = 1 / (power - 1).sqrt()
    mu = (1 / de).apply(mpmath.asinh, lambda t: 1 / mpmath.sqrt(1 + t * t)) / n
    if n % 2:
        ms = [*range(-n + 1, 0, 2), *range(2, n, 2)]
    else:
        ms = list(range(-n + 1, n, 2))
    zeros = []
    for m in ms:
        sz = _sz_sin(_sz_pi() * m / (2 * n))
        exact = _Sized(mpmath.sinpi(mpmath.mpf(m) / (2 * n)), sz.s)
        # z = -conj(1j / sin(...)) = 1j / sin(...)
        zeros.append(_Sized(mpmath.mpc(0, 1)) / exact)
    sh = mu.apply(mpmath.sinh, mpmath.cosh)
    ch = mu.apply(mpmath.cosh, mpmath.sinh)
    poles = []
    for m in range(-n + 1, n, 2):
        angle = _sz_pi() * m / (2 * n)
        c = mpmath.cospi(mpmath.mpf(m) / (2 * n))
        s = mpmath.sinpi(mpmath.mpf(m) / (2 * n))
        re = -_Sized(c, abs(c) + abs(s) * angle.s)
        im = -_Sized(s, abs(s) + abs(c) * angle.s)
        p = sh * re + _Sized(mpmath.mpc(0, 1)) * (ch * im)
        poles.append(1 / p)
    k = (_sz_prod([-p for p in poles]) / _sz_prod([-z for z in zeros])).real()
    return zeros, poles, k


def _sz_lp2lp(z, p, k, wo):
    degree = len(p) - len(z)
    return [x * wo for x in z], [x * wo for x in p], k * _sz_prod([wo] * degree)


def _sz_lp2hp(z, p, k, wo):
    degree = len(p) - len(z)
    zero = _Sized(mpmath.mpc(0))
    k_hp = k * (_sz_prod([-x for x in z]) / _sz_prod([-x for x in p])).real()
    return [wo / x for x in z] + [zero] * degree, [wo / x for x in p], k_hp


def _sz_split(xs, wo):
    """x +- sqrt(x^2 - wo^2), the plus branch first, as lp2bp_zpk does."""
    roots = [(x * x - wo * wo).sqrt() for x in xs]
    return [x + r for x, r in zip(xs, roots, strict=True)] + [
        x - r for x, r in zip(xs, roots, strict=True)
    ]


def _sz_lp2bp(z, p, k, wo, bw):
    degree = len(p) - len(z)
    half = bw / 2
    zero = _Sized(mpmath.mpc(0))
    z_bp = _sz_split([x * half for x in z], wo) + [zero] * degree
    p_bp = _sz_split([x * half for x in p], wo)
    return z_bp, p_bp, k * _sz_prod([bw] * degree)


def _sz_lp2bs(z, p, k, wo, bw):
    degree = len(p) - len(z)
    half = bw / 2
    j = _Sized(mpmath.mpc(0, 1))
    z_bs = _sz_split([half / x for x in z], wo) + [j * wo] * degree + [-(j * wo)] * degree
    p_bs = _sz_split([half / x for x in p], wo)
    k_bs = k * (_sz_prod([-x for x in z]) / _sz_prod([-x for x in p])).real()
    return z_bs, p_bs, k_bs


def _sz_bilinear(z, p, k):
    """bilinear_zpk(z, p, k, fs=2): fs2 = 4."""
    degree = len(p) - len(z)
    fs2 = _Sized(mpmath.mpf(4))
    z_z = [(fs2 + x) / (fs2 - x) for x in z] + [_Sized(mpmath.mpc(-1))] * degree
    p_z = [(fs2 + x) / (fs2 - x) for x in p]
    k_z = k * (_sz_prod([fs2 - x for x in z]) / _sz_prod([fs2 - x for x in p])).real()
    return z_z, p_z, k_z


# Band types, coded by number in the datasets (inputs are numbers).
_BTYPES = ("lowpass", "highpass", "bandpass", "bandstop")


def _sz_iirfilter(n: int, wn: list, btype: str, analog: bool, proto) -> tuple:
    """scipy.signal.iirfilter's zpk steps after the prototype."""
    z, p, k = proto
    if analog:
        warped = [_Sized(mpmath.mpf(w)) for w in wn]
    else:
        # warped = 2 fs tan(pi Wn / fs) with fs = 2
        warped = [4 * _sz_tan(_sz_pi() * mpmath.mpf(w) / 2) for w in wn]
    if btype in ("lowpass", "highpass"):
        if len(wn) != 1:
            raise ValueError(f"{btype} takes one critical frequency")
        f = _sz_lp2lp if btype == "lowpass" else _sz_lp2hp
        z, p, k = f(z, p, k, warped[0])
    else:
        if len(wn) != 2 or not wn[0] < wn[1]:
            raise ValueError(f"{btype} takes two increasing critical frequencies")
        bw = warped[1] - warped[0]
        wo = (warped[0] * warped[1]).sqrt()
        f = _sz_lp2bp if btype == "bandpass" else _sz_lp2bs
        z, p, k = f(z, p, k, wo, bw)
    if not analog:
        z, p, k = _sz_bilinear(z, p, k)
    return z, p, k


def _sz_zpk2tf(z, p, k) -> tuple[list[_Sized], list[_Sized]]:
    """zpk2tf: b = k poly(z), a = poly(p)."""
    return [k * c for c in _sz_real_poly(z)], _sz_real_poly(p)


def _filter_args(n, wn, btype, analog) -> tuple[int, list, str, bool]:
    if n != int(n) or not 1 <= n <= 24 or btype not in range(len(_BTYPES)):
        raise ValueError(f"bad filter inputs {n}, {wn}, {btype}")
    return int(n), [mpmath.mpf(w) for w in wn], _BTYPES[int(btype)], bool(analog)


def _flush(x: _Sized):
    """The value, with each part below 10^(-dps/2) times the size set to 0.

    Such a part is an exact zero of the definition (a coefficient that a
    symmetric design cancels, as at Wn = 0.5, or the real part of a pole on
    the imaginary axis) that the working precision leaves as a residue of
    about 10^-dps times the size, which would round to different doubles at
    different precisions. Rule C cannot tell the two apart (both are far below
    T s), so flushing only makes the reference reproducible."""
    tiny = mpmath.mpf(10) ** (-(mpmath.mp.dps // 2)) * x.s
    re, im = mpmath.re(x.v), mpmath.im(x.v)
    re = 0 if abs(re) <= tiny else re
    im = 0 if abs(im) <= tiny else im
    return mpmath.mpc(re, im) if isinstance(x.v, mpmath.mpc) else mpmath.mpf(re)


def _mp_doubles(xs: list[_Sized]) -> list:
    return [_flush(x) for x in xs]


def _sizes(xs: list[_Sized]) -> list[float]:
    return [float(x.s) for x in xs]


# Butterworth (scipy.signal.butter, output 'ba').


def _butter_parts(n, wn, btype, analog):
    n, wn, btype, analog = _filter_args(n, wn, btype, analog)
    return _sz_zpk2tf(*_sz_iirfilter(n, wn, btype, analog, _sz_buttap(n)))


def _mp_butter(n, wn, btype, analog):
    b, a = _butter_parts(n, wn, btype, analog)
    return _mp_doubles(b), _mp_doubles(a)


def _butter_scales(n: float, wn: tuple[float, ...], btype: float, analog: float):
    with mpmath.workdps(30):
        b, a = _butter_parts(mpmath.mpf(n), list(wn), btype, analog)
        return {"b": _sizes(b), "a": _sizes(a)}


def _sc_wn(wn: list[float]):
    return wn[0] if len(wn) == 1 else list(wn)


def _sc_butter(n: float, wn: list[float], btype: float, analog: float):
    b, a = sg.butter(int(n), _sc_wn(wn), btype=_BTYPES[int(btype)], analog=bool(analog))
    return list(b), list(a)


# Critical frequencies on the filter grids: digital ones in units of the Nyquist
# frequency, analog ones in rad/s.
_DIGITAL_WN = {
    "lowpass": ((0.02,), (0.2,), (0.5,), (0.9,)),
    "highpass": ((0.02,), (0.3,), (0.9,)),
    "bandpass": ((0.2, 0.4), (0.05, 0.9)),
    "bandstop": ((0.2, 0.4), (0.05, 0.9)),
}
_ANALOG_WN = {
    "lowpass": ((2.0,),),
    "highpass": ((2.0,),),
    "bandpass": ((1.0, 3.0),),
    "bandstop": ((1.0, 3.0),),
}


def _iir_grid(orders: range, analog_orders: range) -> list[tuple]:
    grid = []
    for code, btype in enumerate(_BTYPES):
        for n in orders:
            grid += [(float(n), wn, float(code), 0.0) for wn in _DIGITAL_WN[btype]]
        for n in analog_orders:
            grid += [(float(n), wn, float(code), 1.0) for wn in _ANALOG_WN[btype]]
    return grid


def _butter_grid() -> list[tuple]:
    return _iir_grid(range(1, 9), range(1, 7))


_SIZE_RULE = (
    "the rounding size of SciPy's own formula sequence (buttap or cheb2ap, lp2lp/lp2hp/"
    "lp2bp/lp2bs_zpk, bilinear_zpk with fs = 2 after prewarping 4 tan(pi Wn/2), zpk2tf by "
    "np.poly's convolutions): a sum keeps the sizes of its terms, a product or quotient "
    "carries its operands' excess over their absolute values to first order, and each "
    "function (tan, exp, sin, 10^x, asinh, sinh, cosh) adds its slope times its argument's "
    "size; |value| where nothing cancels. A sound double evaluation errs by a small "
    "multiple of 2^-53 times this (tested)"
)

_BUTTER_GRID_TEXT = (
    "Orders 1 to 8, digital: lowpass Wn 0.02, 0.2, 0.5, 0.9; highpass 0.02, 0.3, 0.9; "
    "bandpass and bandstop [0.2, 0.4] and [0.05, 0.9] (units of the Nyquist frequency). "
    "Orders 1 to 6, analog: lowpass and highpass Wn 2, bandpass and bandstop [1, 3] (rad/s). "
    "Band types coded 0 lowpass, 1 highpass, 2 bandpass, 3 bandstop; analog 1, digital 0"
)

BUTTER = Spec(
    name="butter",
    description=(
        "Butterworth filter design, scipy.signal.butter(N, Wn, btype, analog, output='ba'): "
        "the analog prototype's poles -exp(1j pi m/(2N)), m = -N+1, -N+3, ..., N-1, moved to "
        "the band by lp2lp/lp2hp/lp2bp/lp2bs_zpk at the critical frequencies (prewarped to "
        "4 tan(pi Wn/2) for a digital filter, then bilinear_zpk with fs = 2), expanded to "
        "polynomials (zpk2tf). Outputs: numerator b and denominator a, highest power first "
        "(N + 1 coefficients each, 2N + 1 for bandpass and bandstop)"
    ),
    inputs=("n", "wn", "btype", "analog"),
    outputs=("b", "a"),
    scale_formulas=(("b", _SIZE_RULE), ("a", _SIZE_RULE)),
    scale_fn=_butter_scales,
    tolerance=1e-13,
    tolerance_reason=(
        "Under rule C (|v - r| <= T max(|r|, s)) with the rounding size of SciPy's formula "
        "sequence as the scale: SciPy is within 2^-48 max(|r|, s) on the grid (tested), so "
        "1e-13, the tolerance used where the conditioning is about 1, leaves a margin of "
        "more than 25 against the tested bound"
    ),
    grid_description=_BUTTER_GRID_TEXT,
    grid=_butter_grid,
    mpmath_fn=_mp_butter,
    scipy_name="scipy.signal.butter",
    scipy_fn=_sc_butter,
)


# IIR filter in zero-pole-gain form (scipy.signal.iirfilter, ftype 'butter',
# output 'zpk'): the zeros and poles are sets, so they are unordered outputs
# (docs/conventions.md, arrays, shared rule 8).


def _iirfilter_parts(n, wn, btype, analog):
    n, wn, btype, analog = _filter_args(n, wn, btype, analog)
    return _sz_iirfilter(n, wn, btype, analog, _sz_buttap(n))


def _mp_iirfilter(n, wn, btype, analog):
    z, p, k = _iirfilter_parts(n, wn, btype, analog)
    return _mp_doubles(z), _mp_doubles(p), k.v


def _iirfilter_scales(n: float, wn: tuple[float, ...], btype: float, analog: float):
    with mpmath.workdps(30):
        z, p, _ = _iirfilter_parts(mpmath.mpf(n), list(wn), btype, analog)
        return {"z": _sizes(z), "p": _sizes(p)}


def _sc_iirfilter(n: float, wn: list[float], btype: float, analog: float):
    z, p, k = sg.iirfilter(
        int(n),
        _sc_wn(wn),
        btype=_BTYPES[int(btype)],
        analog=bool(analog),
        ftype="butter",
        output="zpk",
    )
    return list(z), list(p), float(k)


def _iirfilter_grid() -> list[tuple]:
    return _iir_grid(range(1, 9), range(1, 7))


IIRFILTER = Spec(
    name="iirfilter",
    description=(
        "IIR filter design in zero-pole-gain form, scipy.signal.iirfilter(N, Wn, btype, "
        "analog, ftype='butter', output='zpk'): the Butterworth prototype (the type sci-rs "
        "implements) moved to the band by lp2lp/lp2hp/lp2bp/lp2bs_zpk (prewarped to "
        "4 tan(pi Wn/2) and bilinear_zpk with fs = 2 for a digital filter). Outputs: the "
        "zeros z and poles p (complex, unordered: compared as sets) and the gain k"
    ),
    inputs=("n", "wn", "btype", "analog"),
    outputs=("z", "p", "k"),
    scale_formulas=(("z", _SIZE_RULE), ("p", _SIZE_RULE)),
    scale_fn=_iirfilter_scales,
    complex_outputs=("z", "p"),
    unordered_outputs=("z", "p"),
    tolerance=1e-13,
    tolerance_reason=(
        "As for butter: with the rounding size as the scale SciPy is within 2^-48 "
        "max(|r|, s) on the grid (tested), so 1e-13 leaves a margin of more than 25 there. "
        "The gain k, a product and quotient of up to 4N rounded factors with no "
        "cancellation, is judged by its relative error: SciPy is within 2^-46 relative "
        "(tested; worst 36 units of 2^-53 at order 8), a margin of more than 10"
    ),
    grid_description=_BUTTER_GRID_TEXT.replace("Orders", "Butterworth, orders", 1),
    grid=_iirfilter_grid,
    mpmath_fn=_mp_iirfilter,
    scipy_name="scipy.signal.iirfilter (ftype 'butter', output 'zpk')",
    scipy_fn=_sc_iirfilter,
)


# Chebyshev type II (scipy.signal.cheby2, output 'ba').


def _cheby2_parts(n, rs, wn, btype):
    n, wn, btype, _ = _filter_args(n, (wn,), btype, 0)
    return _sz_zpk2tf(*_sz_iirfilter(n, wn, btype, False, _sz_cheb2ap(n, rs)))


def _mp_cheby2(n, rs, wn, btype):
    b, a = _cheby2_parts(n, rs, wn, btype)
    return _mp_doubles(b), _mp_doubles(a)


def _cheby2_scales(n: float, rs: float, wn: float, btype: float):
    with mpmath.workdps(30):
        b, a = _cheby2_parts(mpmath.mpf(n), rs, mpmath.mpf(wn), btype)
        return {"b": _sizes(b), "a": _sizes(a)}


def _sc_cheby2(n: float, rs: float, wn: float, btype: float):
    b, a = sg.cheby2(int(n), rs, wn, btype=_BTYPES[int(btype)])
    return list(b), list(a)


def _cheby2_grid() -> list[tuple]:
    return [
        (float(n), rs, wn, float(code))
        for code in (0, 1)
        for n in range(1, 9)
        for rs in (20.0, 40.0, 80.0)
        for wn in (0.2, 0.3, 0.6)
    ]


CHEBY2 = Spec(
    name="cheby2",
    description=(
        "Chebyshev type II digital filter design, scipy.signal.cheby2(N, rs, Wn, btype, "
        "output='ba'): the prototype cheb2ap(N, rs) (stopband edge 1, rs dB down there: "
        "eps = 1/sqrt(10^(rs/10) - 1), mu = asinh(1/eps)/N, zeros 1j/sin(pi m/(2N)) with "
        "m = 0 left out for odd N, poles 1/(sinh(mu) Re q + 1j cosh(mu) Im q) for "
        "q = -exp(1j pi m/(2N))), lp2lp_zpk or lp2hp_zpk at 4 tan(pi Wn/2), bilinear_zpk "
        "with fs = 2, zpk2tf. Outputs: b and a, highest power first"
    ),
    inputs=("n", "rs", "wn", "btype"),
    outputs=("b", "a"),
    scale_formulas=(("b", _SIZE_RULE), ("a", _SIZE_RULE)),
    scale_fn=_cheby2_scales,
    tolerance=1e-13,
    tolerance_reason=(
        "As for butter: with the rounding size as the scale SciPy is within 2^-48 "
        "max(|r|, s) on the grid (tested), so 1e-13 leaves a margin of more than 25"
    ),
    grid_description=(
        "Orders 1 to 8, stopband attenuation rs 20, 40 and 80 dB, stopband edge Wn 0.2, 0.3 "
        "and 0.6 (units of the Nyquist frequency), lowpass (code 0) and highpass (code 1), the "
        "band types scirs2-signal's cheby2 designs"
    ),
    grid=_cheby2_grid,
    mpmath_fn=_mp_cheby2,
    scipy_name="scipy.signal.cheby2",
    scipy_fn=_sc_cheby2,
)


# Window-method FIR design (scipy.signal.firwin, one cutoff).

_FIR_WINDOWS = ("boxcar", "hamming", "hann", "blackman")  # coded 0 to 3


def _sz_sinc(x: _Sized, exact) -> _Sized:
    """np.sinc(x) = sin(pi x)/(pi x) (1 at 0), with the exact value sinc(exact)."""
    if exact == 0:
        return _Sized(mpmath.mpf(1))
    y = _sz_pi() * x
    v = _sz_sin(y) / y
    return _Sized(mpmath.sinpi(exact) / (mpmath.pi * exact), v.s)


def _firwin_args(numtaps, cutoff, window, pass_zero) -> tuple[int, mpmath.mpf, str, bool]:
    if numtaps != int(numtaps) or numtaps < 1 or window not in range(len(_FIR_WINDOWS)):
        raise ValueError(f"firwin: bad inputs {numtaps}, {cutoff}, {window}")
    n, high = int(numtaps), not pass_zero
    if high and n % 2 == 0:
        raise ValueError("firwin: a highpass filter needs an odd number of taps")
    return n, mpmath.mpf(cutoff), _FIR_WINDOWS[int(window)], high


def _firwin_parts(numtaps, cutoff, window, pass_zero) -> list[_Sized]:
    n, fc, name, high = _firwin_args(numtaps, cutoff, window, pass_zero)
    left, right = (fc, mpmath.mpf(1)) if high else (mpmath.mpf(0), fc)
    alpha = Fraction(n - 1, 2)
    ms = [Fraction(i) - alpha for i in range(n)]
    sf = 1 if high else 0  # SciPy's scale frequency: 0 for lowpass, 1 (Nyquist) for highpass
    h, c = [], []
    for m, (w, ws) in zip(ms, _window(name, n, False), strict=True):
        mm = _mp(m)
        term = _Sized(right) * _sz_sinc(_Sized(right) * mm, right * mm)
        if left:
            term = term - _Sized(left) * _sz_sinc(_Sized(left) * mm, left * mm)
        h.append(term * _Sized(w, ws))
        arg = _sz_pi() * mm * sf
        c.append(_Sized(mpmath.cospi(mm * sf), _sz_cos(arg).s))
    total = _Sized(mpmath.mpf(0))
    for x, y in zip(h, c, strict=True):
        total = total + x * y
    return [x / total for x in h]


def _mp_firwin(numtaps, cutoff, window, pass_zero):
    return _mp_doubles(_firwin_parts(numtaps, cutoff, window, pass_zero))


def _firwin_scales(numtaps: float, cutoff: float, window: float, pass_zero: float):
    with mpmath.workdps(30):
        return {"h": _sizes(_firwin_parts(numtaps, cutoff, window, pass_zero))}


def _sc_firwin(numtaps: float, cutoff: float, window: float, pass_zero: float):
    h = sg.firwin(int(numtaps), cutoff, window=_FIR_WINDOWS[int(window)], pass_zero=bool(pass_zero))
    return list(h)


def _firwin_grid() -> list[tuple]:
    low = (3, 4, 5, 6, 7, 8, 9, 16, 17, 32, 33)
    high = (3, 5, 7, 9, 17, 33)
    grid = []
    for code in range(len(_FIR_WINDOWS)):
        for fc in (0.1, 0.3, 0.77):
            grid += [(float(n), fc, float(code), 1.0) for n in low]
            grid += [(float(n), fc, float(code), 0.0) for n in high]
    return grid


FIRWIN = Spec(
    name="firwin",
    description=(
        "Window-method FIR filter, scipy.signal.firwin(numtaps, cutoff, window, pass_zero) "
        "with one cutoff: h_i = (right sinc(right m_i) - left sinc(left m_i)) w_i with "
        "m_i = i - (numtaps - 1)/2, the band [0, cutoff] (lowpass) or [cutoff, 1] "
        "(highpass), w the symmetric window, then scaled so that the response is 1 at "
        "frequency 0 (lowpass) or at the Nyquist frequency (highpass): h / sum_i h_i "
        "cos(pi m_i f). Output: the taps h"
    ),
    inputs=("numtaps", "cutoff", "window", "pass_zero"),
    outputs=("h",),
    scale_formulas=(
        (
            "h",
            (
                "the rounding size of SciPy's formula sequence (np.sinc as sin(pi x)/(pi x), "
                "the window's scale as in get_window, the sum for the scaling), as for butter: "
                "a sum keeps the sizes of its terms, products and quotients carry their "
                "operands' excess, sin and cos add their slope times the argument's size. A "
                "sound double evaluation errs by a small multiple of 2^-53 times this (tested)"
            ),
        ),
    ),
    scale_fn=_firwin_scales,
    tolerance=1e-13,
    tolerance_reason=(
        "Under rule C with the rounding size as the scale: SciPy is within 2^-48 max(|r|, s) "
        "on the grid (tested), so 1e-13 leaves a margin of more than 25"
    ),
    grid_description=(
        "Windows boxcar, hamming, hann and blackman (coded 0 to 3, the ones scirs2-signal's "
        "firwin offers), cutoffs 0.1, 0.3 and 0.77 (units of the Nyquist frequency); lowpass "
        "(pass_zero 1) with 3 to 9, 16, 17, 32 and 33 taps, highpass (pass_zero 0) with 3, 5, "
        "7, 9, 17 and 33 taps (SciPy refuses an even number of taps for a highpass filter; "
        "scirs2-signal refuses fewer than 3)"
    ),
    grid=_firwin_grid,
    mpmath_fn=_mp_firwin,
    scipy_name="scipy.signal.firwin",
    scipy_fn=_sc_firwin,
)


# Transfer function to zeros, poles and gain (scipy.signal.tf2zpk). The zeros
# and poles are the roots of b and a (highest power first): unordered outputs,
# listed by increasing real part, then imaginary part.


def _tf_roots(c: list) -> list:
    """The roots of the polynomial with (exact double) coefficients c, highest
    power first, at the working precision, sorted by (real, imaginary) part."""
    c = [mpmath.mpf(x) for x in c]
    if len(c) < 2:
        return []
    roots = mpmath.polyroots(c, maxsteps=400, extraprec=2 * mpmath.mp.prec)
    roots = [mpmath.mpc(r) for r in roots]
    return sorted(roots, key=lambda r: (float(r.real), float(r.imag)))


def _tf_root_sizes(c: list, roots: list) -> list:
    """Wilkinson's condition of each root under coefficient-wise rounding:
    sum_j |c_j| |z|^(d-j) / |p'(z)|, the error a rounding of every coefficient
    by 2^-53 moves the root by, in units of 2^-53."""
    c = [mpmath.mpf(x) for x in c]
    d = len(c) - 1
    out = []
    for z in roots:
        size = mpmath.fsum(abs(cj) * abs(z) ** (d - j) for j, cj in enumerate(c))
        slope = mpmath.polyval([(d - j) * cj for j, cj in enumerate(c[:-1])], z)
        out.append(size / abs(slope) + abs(z))
    return out


def _tf2zpk_parts(b, a):
    roots_b, roots_a = _tf_roots(b), _tf_roots(a)
    z = [_Sized(r, s) for r, s in zip(roots_b, _tf_root_sizes(b, roots_b), strict=True)]
    p = [_Sized(r, s) for r, s in zip(roots_a, _tf_root_sizes(a, roots_a), strict=True)]
    return z, p


def _tf_check(b, a) -> None:
    if not b or not a or b[0] == 0 or a[0] == 0 or b[-1] == 0 or a[-1] == 0:
        raise ValueError("tf2zpk grid: leading and trailing coefficients must be non-zero")


def _mp_tf2zpk(b: list, a: list):
    _tf_check(b, a)
    z, p = _tf2zpk_parts(b, a)
    return _mp_doubles(z), _mp_doubles(p), mpmath.mpf(b[0]) / mpmath.mpf(a[0])


def _tf2zpk_scales(b: tuple[float, ...], a: tuple[float, ...]):
    # At the generator's first precision, so the roots sort as in mpmath_fn.
    with mpmath.workdps(PRECISIONS[0]):
        z, p = _tf2zpk_parts(list(b), list(a))
        return {"z": _sizes(z), "p": _sizes(p)}


def _sc_tf2zpk(b: list[float], a: list[float]):
    z, p, k = sg.tf2zpk(b, a)
    return list(z), list(p), float(k)


# Root sets for the grid (exact fractions): real roots, and complex pairs
# x +- iy given as (x, y), all inside the unit circle and well apart.
_TF_REAL = (
    Fraction(1, 2), Fraction(-1, 2), Fraction(1, 4), Fraction(-3, 4),
    Fraction(7, 8), Fraction(-1, 8), Fraction(5, 8), Fraction(-7, 8),
)  # fmt: skip
_TF_PAIRS = (
    (Fraction(3, 10), Fraction(3, 5)),
    (Fraction(-3, 5), Fraction(9, 20)),
    (Fraction(1, 10), Fraction(-9, 10)),
    (Fraction(-1, 5), Fraction(1, 5)),
)


def _tf_poly(lead: Fraction, real: list, pairs: list) -> tuple[float, ...]:
    """lead prod (x - r) prod (x^2 - 2 x u + u^2 + v^2), expanded exactly, then
    each coefficient rounded once."""
    c = [lead]
    factors = [[Fraction(1), -r] for r in real]
    factors += [[Fraction(1), -2 * u, u * u + v * v] for u, v in pairs]
    for f in factors:
        nxt = [Fraction(0)] * (len(c) + len(f) - 1)
        for i, x in enumerate(c):
            for j, y in enumerate(f):
                nxt[i + j] += x * y
        c = nxt
    return tuple(float(x) for x in c)


def _tf_reals(d: int) -> tuple[float, ...]:
    return _tf_poly(Fraction(1, 2), list(_TF_REAL[:d]), [])


def _tf_mixed(d: int) -> tuple[float, ...]:
    return _tf_poly(
        Fraction(1), list(_TF_REAL[d - 1 : d]) if d % 2 else [], list(_TF_PAIRS[: d // 2])
    )


def _tf2zpk_grid() -> list[tuple]:
    pairs = (
        (0, 1), (1, 0), (1, 1), (2, 1), (1, 2), (2, 2), (3, 1), (1, 3), (3, 3), (4, 2),
        (2, 4), (4, 4), (5, 5), (6, 4), (4, 6), (6, 6), (7, 7), (8, 8), (5, 8), (8, 3),
    )  # fmt: skip
    grid = [(_tf_reals(d), _tf_mixed(e)) for d, e in pairs]
    grid += [(_tf_mixed(d), _tf_reals(e)) for d, e in pairs if d and e]
    # Butterworth denominators (finding 125: butter(8, 0.3) loses every pole), from
    # this file's own butter reference, rounded once.
    for n in (4, 8):
        with mpmath.workdps(PRECISIONS[0]):
            _, a = _mp_butter(mpmath.mpf(n), [mpmath.mpf(0.3)], 0, 0)
        grid.append(((1.0,), tuple(float(x) for x in a)))
    # Finding 125's cubic, roots 1/2, -1/2, 1/4 (exact coefficients).
    grid.append(((1.0,), (1.0, -0.25, -0.25, 0.0625)))
    return grid


TF2ZPK = Spec(
    name="tf2zpk",
    description=(
        "Zeros, poles and gain of a transfer function b/a (coefficients highest power "
        "first), scipy.signal.tf2zpk(b, a): z the roots of b, p the roots of a, k = b_0/a_0. "
        "Outputs: z and p (complex, unordered: compared as sets; listed by increasing real, "
        "then imaginary part) and k. mpmath route: mpmath.polyroots on the exact double "
        "coefficients"
    ),
    inputs=("b", "a"),
    outputs=("z", "p", "k"),
    scale_formulas=(
        (
            "z",
            (
                "|z_i| + sum_j |b_j| |z_i|^(d-j) / |b'(z_i)|: Wilkinson's condition of the "
                "root, so a root finder whose answer is the exact root of coefficients each "
                "within a small multiple of 2^-53 of b's errs by about that multiple of "
                "2^-53 times this (tested)"
            ),
        ),
        ("p", "the same for a"),
    ),
    scale_fn=_tf2zpk_scales,
    complex_outputs=("z", "p"),
    unordered_outputs=("z", "p"),
    tolerance=1e-13,
    tolerance_reason=(
        "Under rule C with the roots' condition as the scale: SciPy (np.roots, the "
        "eigenvalues of the companion matrix) is within 2^-48 max(|r|, s) on the grid "
        "(tested), so 1e-13 leaves a margin of more than 25; k is one division"
    ),
    grid_description=(
        "Pairs of polynomials of degrees 0 to 8: b = 0.5 prod (x - r) over the first d of the "
        "real roots 1/2, -1/2, 1/4, -3/4, 7/8, -1/8, 5/8, -7/8, and a monic with the first "
        "floor(e/2) of the pairs 0.3 +- 0.6i, -0.6 +- 0.45i, 0.1 -+ 0.9i, -0.2 +- 0.2i (plus "
        "the e-th real root for odd e), for (d, e) = (0, 1), (1, 0), (1, 1), (2, 1), (1, 2), "
        "(2, 2), (3, 1), (1, 3), (3, 3), (4, 2), (2, 4), (4, 4), (5, 5), (6, 4), (4, 6), "
        "(6, 6), (7, 7), (8, 8), (5, 8), (8, 3), and the same with the two kinds swapped "
        "where both degrees are positive; coefficients expanded exactly and rounded once. "
        "Also b = [1] over the denominators of butter(4, 0.3) and butter(8, 0.3) and over "
        "[1, -0.25, -0.25, 0.0625] (roots 1/2, -1/2, 1/4). Every root "
        "is simple and the leading and trailing coefficients are non-zero"
    ),
    grid=_tf2zpk_grid,
    mpmath_fn=_mp_tf2zpk,
    scipy_name="scipy.signal.tf2zpk",
    scipy_fn=_sc_tf2zpk,
)


# Frequency response (scipy.signal.freqz with fs = 2, worN an array): h at the
# frequencies f (units of the Nyquist frequency) is B(e^-j pi f)/A(e^-j pi f),
# with b and a highest power first, i.e. the coefficient of z^-k at index k.


def _fz_eval(c: list, f) -> tuple[_Sized, mpmath.mpf]:
    """sum c_k e^(-j pi f k), exact phases (cospi, sinpi), with its rounding size
    sum |c_k| (1 + pi k): each term's own rounding, plus the rounding of
    w = pi f (at most 2^-53 pi), which moves the phase of term k by k times
    that."""
    total = mpmath.mpc(0)
    size = mpmath.mpf(0)
    for k, ck in enumerate(c):
        ck = mpmath.mpf(ck)
        t = f * k
        total += ck * mpmath.mpc(mpmath.cospi(t), -mpmath.sinpi(t))
        size += abs(ck) * (1 + mpmath.pi * k)
    return _Sized(total, size), size


def _freqz_parts(b, a, f) -> list[_Sized]:
    out = []
    for fi in f:
        fi = mpmath.mpf(fi)
        num, _ = _fz_eval(b, fi)
        den, den_size = _fz_eval(a, fi)
        h = num.v / den.v
        out.append(_Sized(h, (num.s + abs(h) * den_size) / abs(den.v)))
    return out


def _fz_check(b, a, f) -> None:
    if not b or not a or not f or a[0] == 0 or any(not 0 <= x <= 1 for x in f):
        raise ValueError("freqz grid: b, a, f non-empty, a_0 != 0, 0 <= f <= 1")


def _mp_freqz(b: list, a: list, f: list):
    _fz_check(b, a, f)
    return _mp_doubles(_freqz_parts(b, a, f))


def _freqz_scales(b: tuple[float, ...], a: tuple[float, ...], f: tuple[float, ...]):
    with mpmath.workdps(30):
        return {"h": _sizes(_freqz_parts(list(b), list(a), list(f)))}


def _sc_freqz(b: list[float], a: list[float], f: list[float]):
    _, h = sg.freqz(b, a, worN=np.asarray(f, dtype=float), fs=2.0)
    return list(h)


_FZ_F = (0.0, 0.1, 0.25, 0.5, 0.77, 0.9, 1.0)


def _freqz_grid() -> list[tuple]:
    filters = [
        ((1.0, 1.0), (1.0,)),
        ((0.25, 0.5, 0.25), (1.0,)),
        ((1.0, -2.5, 3.0, -1.25, 0.5), (1.0,)),
        ((1.0,), (1.0, -0.9)),
        ((0.5, 0.5), (1.0, -0.2)),
        ((1.0, 0.0, -1.0), (1.0, -1.2, 0.81)),
        ((1.0, 2.0, 3.0, 4.0), (1.0, -0.5)),
        ((1.0,), (1.0, 0.5, 0.25, 0.125)),
        ((2.0, -1.0), (4.0, 1.0, 0.5)),
        ((3e-13, 6e-13, 3e-13), (1.0, -1.7, 0.72)),
        ((1.0,), (1e-11,)),
        ((1e-12,), (1.0, -(1.0 - 1e-11))),
    ]
    for n, wn in ((2, 0.3), (4, 0.3), (8, 0.2)):
        with mpmath.workdps(PRECISIONS[0]):
            b, a = _mp_butter(mpmath.mpf(n), [mpmath.mpf(wn)], 0, 0)
        filters.append((tuple(float(x) for x in b), tuple(float(x) for x in a)))
    with mpmath.workdps(PRECISIONS[0]):
        h = _mp_firwin(mpmath.mpf(17), mpmath.mpf(0.3), 1, 1)
    filters.append((tuple(float(x) for x in h), (1.0,)))
    return [(b, a, _FZ_F) for b, a in filters]


FREQZ = Spec(
    name="freqz",
    description=(
        "Frequency response of a digital filter, scipy.signal.freqz(b, a, worN=f, fs=2): "
        "h_i = B(e^(-j pi f_i))/A(e^(-j pi f_i)) with B(z) = sum_k b_k z^k, A likewise "
        "(b and a highest power of z^-1 first, so b_k multiplies z^-k), at the frequencies "
        "f in units of the Nyquist frequency. Output: h (complex), one value per frequency"
    ),
    inputs=("b", "a", "f"),
    outputs=("h",),
    scale_formulas=(
        (
            "h",
            (
                "(sum_k |b_k| (1 + pi k) + |h| sum_k |a_k| (1 + pi k)) / |A|: the rounding "
                "size of the two sums (each term's own rounding, and the rounding of "
                "w = pi f, which moves term k's phase by k times it), carried through the "
                "division"
            ),
        ),
    ),
    scale_fn=_freqz_scales,
    complex_outputs=("h",),
    tolerance=1e-13,
    tolerance_reason=(
        "Under rule C with the rounding size of the two sums as the scale: SciPy (polyval "
        "at exp(-1j w)) is within 2^-48 max(|r|, s) on the grid (tested), so 1e-13 leaves a "
        "margin of more than 25"
    ),
    grid_description=(
        "Frequencies f = 0, 0.1, 0.25, 0.5, 0.77, 0.9, 1 (units of the Nyquist frequency) for "
        "each of the filters b/a: FIR [1, 1], [0.25, 0.5, 0.25], [1, -2.5, 3, -1.25, 0.5], "
        "and firwin(17, 0.3) (Hamming); IIR [1]/[1, -0.9], [0.5, 0.5]/[1, -0.2], "
        "[1, 0, -1]/[1, -1.2, 0.81], [1, 2, 3, 4]/[1, -0.5], [1]/[1, 0.5, 0.25, 0.125], "
        "[2, -1]/[4, 1, 0.5], [3e-13, 6e-13, 3e-13]/[1, -1.7, 0.72], the pure gain "
        "[1]/[1e-11], the one-pole [1e-12]/[1, -(1 - 1e-11)] (|A(1)| = 1e-11), and "
        "butter(2, 0.3), butter(4, 0.3), butter(8, 0.2) from this file's butter reference, "
        "rounded once"
    ),
    grid=_freqz_grid,
    mpmath_fn=_mp_freqz,
    scipy_name="scipy.signal.freqz",
    scipy_fn=_sc_freqz,
)


# Second-order IIR notch (scipy.signal.iirnotch with fs = 2): with
# beta = tan(pi w0 / (2 Q)) and gain = 1/(1 + beta),
# b = gain [1, -2 cos(pi w0), 1] and a = [1, -2 gain cos(pi w0), 2 gain - 1].


def _notch_parts(w0, q) -> tuple[list, list]:
    w0, q = _Sized(mpmath.mpf(w0)), _Sized(mpmath.mpf(q))
    if not 0 < w0.v < 1 or not q.v > 0:
        raise ValueError(f"bad iirnotch inputs {w0.v}, {q.v}")
    pi = _sz_pi()
    bw = (w0 / q) * pi
    beta = _sz_tan(bw / 2)
    gain = _Sized(mpmath.mpf(1)) / (1 + beta)
    c = _sz_cos(w0 * pi)
    b = [gain, gain * (-2 * c), gain]
    a = [_Sized(mpmath.mpf(1)), -2 * gain * c, 2 * gain - 1]
    return b, a


def _mp_iirnotch(w0, q):
    b, a = _notch_parts(w0, q)
    return _mp_doubles(b), _mp_doubles(a)


def _iirnotch_scales(w0: float, q: float):
    with mpmath.workdps(30):
        b, a = _notch_parts(w0, q)
        return {"b": _sizes(b), "a": _sizes(a)}


def _sc_iirnotch(w0: float, q: float):
    b, a = sg.iirnotch(w0, q, fs=2.0)
    return list(b), list(a)


def _iirnotch_grid() -> list[tuple]:
    return [
        (w0, q)
        for w0 in (0.01, 0.1, 0.25, 0.5, 0.6, 0.9, 0.99)
        for q in (1.0, 2.0, 10.0, 30.0, 100.0, 1000.0)
    ]


IIRNOTCH = Spec(
    name="iirnotch",
    description=(
        "Second-order IIR notch filter, scipy.signal.iirnotch(w0, Q, fs=2): with "
        "beta = tan(pi w0/(2 Q)) and gain = 1/(1 + beta), b = gain [1, -2 cos(pi w0), 1] and "
        "a = [1, -2 gain cos(pi w0), 2 gain - 1]; zeros at e^(+-j pi w0), gain 1 at DC and "
        "Nyquist, -3 dB bandwidth w0/Q (units of the Nyquist frequency). Outputs: b and a"
    ),
    inputs=("w0", "q"),
    outputs=("b", "a"),
    scale_formulas=(("b", _SIZE_RULE), ("a", _SIZE_RULE)),
    scale_fn=_iirnotch_scales,
    tolerance=1e-13,
    tolerance_reason=(
        "Under rule C with the rounding size of SciPy's formula sequence as the scale: SciPy "
        "is within 2^-48 max(|r|, s) on the grid (tested), so 1e-13 leaves a margin of more "
        "than 25"
    ),
    grid_description=(
        "Notch frequency w0 = 0.01, 0.1, 0.25, 0.5, 0.6, 0.9, 0.99 (units of the Nyquist "
        "frequency) by quality factor Q = 1, 2, 10, 30, 100, 1000"
    ),
    grid=_iirnotch_grid,
    mpmath_fn=_mp_iirnotch,
    scipy_name="scipy.signal.iirnotch",
    scipy_fn=_sc_iirnotch,
)


# Linear filtering (roadmap step 3, part 85; rule C in docs/conventions.md):
# lfilter, lfilter_zi, sosfilt, sosfiltfilt, filtfilt and lfilter on butter
# designs. Every filter runs as SciPy's transposed direct form II
# (scipy/signal/_lfilter.c, _sosfilt.pyx): y_n = b_0 x_n + z_0, then
# z_k = b_(k+1) x_n - a_(k+1) y_n + z_(k+1), the coefficients divided by a_0
# first. The mpmath route runs that recursion at the working precision. Its
# rounding size (rule C's scale) is not a _Sized carried through the recursion,
# whose sum of sizes would grow like (sum |a_k|)^n: a rounding error made at
# step j enters the output through the filter 1/A, so the size is the
# convolution of |g| (g the impulse response of 1/A) with the size of what
# step j adds up, as for any linear recurrence (Higham, Accuracy and Stability
# of Numerical Algorithms, 2nd ed., section 3.1, applied to the recurrence).


def _lf_normalise(b: list, a: list) -> tuple[list, list]:
    """b / a_0 and a / a_0 as SciPy forms them (_Sized), padded with zeros to a
    common length."""
    if not a or a[0].v == 0 or not b:
        raise ValueError("lfilter: b and a non-empty, a_0 != 0")
    if a[0].v != 1:
        b = [x / a[0] for x in b]
        a = [x / a[0] for x in a]
    n = max(len(a), len(b))
    zero = _Sized(mpmath.mpf(0))
    return [*b, *[zero] * (n - len(b))], [*a, *[zero] * (n - len(a))]


def _lf_impulse(a: list, n: int) -> list:
    """The first n terms of the impulse response of 1/A (a_0 = 1)."""
    g = []
    for m in range(n):
        v = mpmath.mpf(1) if m == 0 else mpmath.mpf(0)
        for k in range(1, min(m, len(a) - 1) + 1):
            v -= a[k] * g[m - k]
        g.append(v)
    return g


def _lf_run(b: list, a: list, x: list, zi: list | None) -> list:
    """SciPy's lfilter recursion on values (a_0 = 1, equal lengths)."""
    order = len(a) - 1
    z = list(zi) if zi is not None else [mpmath.mpf(0)] * order
    y = []
    for xn in x:
        yn = b[0] * xn + (z[0] if order else 0)
        for k in range(order):
            nxt = z[k + 1] if k + 1 < order else 0
            z[k] = b[k + 1] * xn - a[k + 1] * yn + nxt
        y.append(yn)
    return y


def _sz_lfilter(b: list, a: list, x: list, zi: list | None = None) -> list:
    """lfilter(b, a, x, zi) on _Sized coefficients, input and initial state,
    with the rounding size of every output element:

        s_m = sum_j |g_(m-j)| c_j + sum_j |h_(m-j)| e_j,
        c_j = |y_j| + sum_k s(b_k) |x_(j-k)| + sum_(k>=1) s(a_k) |y_(j-k)| + s(zi_j),

    g the impulse response of 1/A, h that of B/A, e_j the input's excess over
    |x_j|, s(zi_j) the initial state's size (it enters y_j). The c_j are the
    sizes that step j adds up (with the coefficients' own rounding), filtered
    by 1/A as every error made at step j is; an input error is filtered by
    B/A. A sound double evaluation errs by a small multiple of 2^-53 s (the
    order plus two times it, to first order)."""
    b, a = _lf_normalise(b, a)
    bv, av = [c.v for c in b], [c.v for c in a]
    xv = [c.v for c in x]
    ziv = None if zi is None else [c.v for c in zi]
    y = _lf_run(bv, av, xv, ziv)
    n, order = len(x), len(a) - 1
    g = _lf_impulse(av, n)
    h = [mpmath.fsum(bv[k] * g[m - k] for k in range(min(m, order) + 1)) for m in range(n)]
    c = []
    for j in range(n):
        t = abs(y[j])
        t += mpmath.fsum(b[k].s * abs(xv[j - k]) for k in range(min(j, order) + 1))
        t += mpmath.fsum(a[k].s * abs(y[j - k]) for k in range(1, min(j, order) + 1))
        if zi is not None and j < order:
            t += zi[j].s
        c.append(t)
    e = [x[j].excess() for j in range(n)]
    out = []
    for m in range(n):
        s = mpmath.fsum(abs(g[m - j]) * c[j] for j in range(m + 1))
        s += mpmath.fsum(abs(h[m - j]) * e[j] for j in range(m + 1) if e[j])
        out.append(_Sized(y[m], s))
    return out


def _sz_lfilter_zi(b: list, a: list) -> list:
    """lfilter_zi(b, a) as SciPy 1.18 forms it: y_inf = sum(b) / sum(a), then
    zi_k = sum_(j>k) (b_j - y_inf a_j), summed from the end."""
    b, a = _lf_normalise(b, a)
    sum_a = sum(a[1:], a[0])
    if sum_a.v == 0:
        raise ValueError("lfilter_zi: sum(a) == 0")
    y_inf = sum(b[1:], b[0]) / sum_a
    terms = [bj - y_inf * aj for bj, aj in zip(b, a, strict=True)]
    zi = []
    for t in reversed(terms[1:]):
        zi.append(zi[-1] + t if zi else t)
    return zi[::-1]


def _sz_odd_ext(x: list, edge: int) -> list:
    """scipy.signal's odd extension by edge samples at each end:
    2 x_0 - x_edge, ..., 2 x_0 - x_1, x, 2 x_(n-1) - x_(n-2), ...,
    2 x_(n-1) - x_(n-1-edge)."""
    left = [2 * x[0] - x[k] for k in range(edge, 0, -1)]
    right = [2 * x[-1] - x[-1 - k] for k in range(1, edge + 1)]
    return [*left, *x, *right]


def _sz_filtfilt(b: list, a: list, x: list, padlen: int) -> list:
    """scipy.signal.filtfilt(b, a, x, padtype='odd', padlen=padlen), method
    'pad': forward from zi = lfilter_zi(b, a) x_ext[0], backward from
    zi y[-1], reversed, the padding cut off."""
    if not len(x) > padlen >= 0:
        raise ValueError("filtfilt: len(x) must exceed padlen")
    ext = _sz_odd_ext(x, padlen)
    zi = _sz_lfilter_zi(b, a)
    y = _sz_lfilter(b, a, ext, [z * ext[0] for z in zi])
    y = _sz_lfilter(b, a, y[::-1], [z * y[-1] for z in zi])[::-1]
    return y[padlen : len(y) - padlen]


def _sos_rows(sos: list) -> list[list]:
    if not sos or len(sos) % 6:
        raise ValueError("sos: a whole number of sections of 6 coefficients")
    rows = [sos[i : i + 6] for i in range(0, len(sos), 6)]
    if any(r[3].v != 1 for r in rows):
        raise ValueError("sos: a_0 must be 1 in every section")
    return rows


def _sz_sosfilt(rows: list, x: list, zi: list | None = None) -> list:
    """sosfilt: the sections (b0 b1 b2 a0 a1 a2) in turn."""
    for i, sec in enumerate(rows):
        x = _sz_lfilter(sec[:3], sec[3:], x, None if zi is None else zi[i])
    return x


def _sz_sosfilt_zi(rows: list) -> list:
    """sosfilt_zi: each section's lfilter_zi times the step gain of the
    sections before it (scale *= sum(b) / sum(a))."""
    out = []
    scale = _Sized(mpmath.mpf(1))
    for sec in rows:
        b, a = sec[:3], sec[3:]
        out.append([scale * z for z in _sz_lfilter_zi(b, a)])
        scale = scale * (sum(b[1:], b[0]) / sum(a[1:], a[0]))
    return out


def _sos_padlen(sos: tuple[float, ...] | list) -> int:
    """sosfiltfilt's padding: 3 (2 n + 1 - min(#(b2 == 0), #(a2 == 0))) for n
    sections."""
    n = len(sos) // 6
    bz = sum(1 for i in range(n) if sos[6 * i + 2] == 0)
    az = sum(1 for i in range(n) if sos[6 * i + 5] == 0)
    return 3 * (2 * n + 1 - min(bz, az))


def _sz_sosfiltfilt(sos: list, x: list) -> list:
    rows = _sos_rows(sos)
    edge = _sos_padlen([c.v for c in sos])
    if not len(x) > edge:
        raise ValueError("sosfiltfilt: len(x) must exceed the padding")
    ext = _sz_odd_ext(x, edge)
    zi = _sz_sosfilt_zi(rows)
    y = _sz_sosfilt(rows, ext, [[z * ext[0] for z in s] for s in zi])
    y = _sz_sosfilt(rows, y[::-1], [[z * y[-1] for z in s] for s in zi])[::-1]
    return y[edge : len(y) - edge]


def _sz_vec(xs) -> list[_Sized]:
    return [_Sized(mpmath.mpf(v)) for v in xs]


def _lf_signal(kind: int, n: int) -> tuple[float, ...]:
    """Test signals: 0 decimals in [-0.5, 0.496], 1 alternating
    (-1)^j (1 + j mod 3), 2 the ramp j/4, 3 the unit impulse."""
    if kind == 0:
        return tuple(((104729 * j + 17) % 997 - 500) / 1000 for j in range(n))
    if kind == 1:
        return tuple(float((-1) ** j * (1 + j % 3)) for j in range(n))
    if kind == 2:
        return tuple(j / 4 for j in range(n))
    return tuple(1.0 if j == 0 else 0.0 for j in range(n))


_LF_SIGNALS_TEXT = (
    "the decimals ((104729 j + 17) mod 997 - 500) / 1000, the alternating (-1)^j (1 + j mod 3) "
    "and the ramp j/4"
)

_LF_SIZE_RULE = (
    "the rounding size of SciPy's transposed direct form II recursion: "
    "s_m = sum_j |g_(m-j)| c_j + sum_j |h_(m-j)| e_j, with c_j = |y_j| + sum_k s(b_k) "
    "|x_(j-k)| + sum_(k>=1) s(a_k) |y_(j-k)| + s(zi_j) the size of what step j adds up, g "
    "the impulse response of 1/A (which carries every error made at step j), h that of B/A, "
    "e_j the input's own rounding; coefficients normalised by a_0 and inputs exact. A sound "
    "double evaluation errs by a small multiple of 2^-53 times this (tested)"
)


def _butter_doubles(n: int, wn: tuple[float, ...], btype: int) -> tuple[tuple, tuple]:
    """butter(n, wn, btype) from this file's reference, rounded once to doubles."""
    with mpmath.workdps(PRECISIONS[0]):
        b, a = _mp_butter(mpmath.mpf(n), [mpmath.mpf(w) for w in wn], btype, 0)
    return tuple(float(x) for x in b), tuple(float(x) for x in a)


# lfilter(b, a, x).


def _lfilter_parts(b, a, x) -> list:
    return _sz_lfilter(_sz_vec(b), _sz_vec(a), _sz_vec(x))


def _mp_lfilter(b, a, x):
    return _mp_doubles(_lfilter_parts(b, a, x))


def _lfilter_scales(b: tuple, a: tuple, x: tuple):
    with mpmath.workdps(30):
        return {"y": _sizes(_lfilter_parts(b, a, x))}


def _sc_lfilter(b: list, a: list, x: list):
    return list(sg.lfilter(b, a, x))


_LF_DESIGNS = ((2, (0.3,), 0), (4, (0.3,), 0), (3, (0.5,), 1), (2, (0.2, 0.5), 2))


def _lfilter_grid() -> list[tuple]:
    filters = [
        ((0.25, 0.5, 0.25), (1.0,)),
        ((0.5, 0.5), (1.0, -0.3)),
        ((1.0,), (1.0, -0.9)),
        ((1.0, 2.0, 1.0), (4.0, -2.0, 0.5)),
        ((0.1, 0.2, 0.3, 0.4), (1.0, 0.5)),
        ((2.0,), (1.0, -1.2, 0.81)),
        ((3.0,), (2.0,)),
    ]
    filters += [_butter_doubles(*d) for d in _LF_DESIGNS]
    return [(b, a, _lf_signal(k, 32)) for b, a in filters for k in range(4)]


LFILTER = Spec(
    name="lfilter",
    description=(
        "Linear filter, scipy.signal.lfilter(b, a, x): y_n = (sum_k b_k x_(n-k) - "
        "sum_(k>=1) a_k y_(n-k)) / a_0 from a zero initial state, by the transposed direct "
        "form II recursion. Output: y, one value per input sample"
    ),
    inputs=("b", "a", "x"),
    outputs=("y",),
    scale_formulas=(("y", _LF_SIZE_RULE),),
    scale_fn=_lfilter_scales,
    tolerance=1e-13,
    tolerance_reason=(
        "Under rule C (|v - r| <= T max(|r|, s)) with the rounding size of SciPy's "
        "recursion as the scale: SciPy is within 2^-48 max(|r|, s) on the grid (tested), so "
        "1e-13, the tolerance used where the conditioning is about 1, leaves a margin of more "
        "than 25"
    ),
    grid_description=(
        "Filters b/a: FIR [0.25, 0.5, 0.25]; IIR [0.5, 0.5]/[1, -0.3], [1]/[1, -0.9], "
        "[1, 2, 1]/[4, -2, 0.5] (a_0 = 4), [0.1, 0.2, 0.3, 0.4]/[1, 0.5] (b longer), "
        "[2]/[1, -1.2, 0.81] (a longer), the pure gain [3]/[2]; and butter(2, 0.3), "
        "butter(4, 0.3), butter(3, 0.5, 'highpass'), butter(2, [0.2, 0.5], 'bandpass') from "
        "this file's butter reference, rounded once. Each on 32 samples of "
        + _LF_SIGNALS_TEXT
        + " and the unit impulse"
    ),
    grid=_lfilter_grid,
    mpmath_fn=_mp_lfilter,
    scipy_name="scipy.signal.lfilter",
    scipy_fn=_sc_lfilter,
)


# lfilter_zi(b, a): the initial state of lfilter for a step response in steady
# state. A length-1 filter (a pure gain) has no state: an empty output.


def _lfilter_zi_parts(b, a) -> list:
    return _sz_lfilter_zi(_sz_vec(b), _sz_vec(a))


def _mp_lfilter_zi(b, a):
    return _mp_doubles(_lfilter_zi_parts(b, a))


def _lfilter_zi_scales(b: tuple, a: tuple):
    with mpmath.workdps(30):
        return {"zi": _sizes(_lfilter_zi_parts(b, a))}


def _sc_lfilter_zi(b: list, a: list):
    return list(sg.lfilter_zi(b, a))


def _lfilter_zi_grid() -> list[tuple]:
    filters = [
        ((2.0,), (1.0,)),
        ((0.5,), (4.0,)),
        ((0.5, 0.5), (1.0, -0.3)),
        ((1.0, 2.0, 1.0), (4.0, -2.0, 0.5)),
        ((1.0, 0.0, -1.0), (1.0, -1.2, 0.81)),
        ((0.1, 0.2, 0.3, 0.4), (1.0, 0.5, 0.0, 0.0)),
    ]
    designs = (
        (2, (0.3,), 0),
        (4, (0.3,), 0),
        (6, (0.5,), 0),
        (3, (0.5,), 1),
        (2, (0.2, 0.5), 2),
        (2, (0.2, 0.5), 3),
    )
    return filters + [_butter_doubles(*d) for d in designs]


LFILTER_ZI = Spec(
    name="lfilter_zi",
    description=(
        "Initial state for lfilter in step-response steady state, scipy.signal.lfilter_zi(b, "
        "a): with b and a divided by a_0 and y_inf = sum(b) / sum(a), "
        "zi_k = sum_(j>k) (b_j - y_inf a_j), k = 0 .. N - 2 (the solution of "
        "zi = A^T zi + B for the companion matrix). Output: zi, one value fewer than the "
        "filter's length (empty for a pure gain)"
    ),
    inputs=("b", "a"),
    outputs=("zi",),
    scale_formulas=(
        (
            "zi",
            (
                "the rounding size of SciPy's formula sequence (normalise by a_0, y_inf = "
                "sum(b)/sum(a), the terms b_j - y_inf a_j summed from the end): a sum keeps the "
                "sizes of its terms, a product or quotient carries its operands' excess over "
                "their absolute values to first order"
            ),
        ),
    ),
    scale_fn=_lfilter_zi_scales,
    tolerance=1e-13,
    tolerance_reason=(
        "Under rule C with the rounding size of SciPy's formula sequence as the scale: SciPy "
        "is within 2^-48 max(|r|, s) on the grid (tested), so 1e-13 leaves a margin of more "
        "than 25"
    ),
    grid_description=(
        "Filters b/a of equal length (sci-rs requires it): the pure gains [2]/[1] and "
        "[0.5]/[4]; [0.5, 0.5]/[1, -0.3], [1, 2, 1]/[4, -2, 0.5], [1, 0, -1]/[1, -1.2, 0.81], "
        "[0.1, 0.2, 0.3, 0.4]/[1, 0.5, 0, 0]; and butter(2, 0.3), butter(4, 0.3), "
        "butter(6, 0.5), butter(3, 0.5, 'highpass'), butter(2, [0.2, 0.5], 'bandpass') and "
        "butter(2, [0.2, 0.5], 'bandstop') from this file's butter reference, rounded once"
    ),
    grid=_lfilter_zi_grid,
    mpmath_fn=_mp_lfilter_zi,
    scipy_name="scipy.signal.lfilter_zi",
    scipy_fn=_sc_lfilter_zi,
)


# Second-order sections (sosfilt, sosfiltfilt). The sections come from this
# file's Butterworth zeros, poles and gain (iirfilter), grouped by hand: each
# conjugate pair of poles (or two real poles, or one) with two zeros (or
# one), the gain in the first section, rounded once to doubles.


def _sos_design(n: int, wn: tuple[float, ...], btype: int) -> tuple[float, ...]:
    with mpmath.workdps(PRECISIONS[0]):
        z, p, k = _iirfilter_parts(mpmath.mpf(n), [mpmath.mpf(w) for w in wn], btype, 0)
        zeros = sorted((_flush(c) for c in z), key=lambda c: (mpmath.re(c), mpmath.im(c)))
        poles = sorted((_flush(c) for c in p), key=lambda c: (mpmath.re(c), mpmath.im(c)))

        def quads(roots: list) -> list[tuple]:
            upper = [r for r in roots if mpmath.im(r) > 0]
            real = [mpmath.re(r) for r in roots if mpmath.im(r) == 0]
            out = [(1, -2 * mpmath.re(r), abs(r) ** 2) for r in upper]
            out += [
                (1, -(real[i] + real[i + 1]), real[i] * real[i + 1])
                for i in range(0, len(real) - 1, 2)
            ]
            if len(real) % 2:
                out.append((1, -real[-1], 0))
            return out

        num, den = quads(zeros), quads(poles)
        num += [(1, 0, 0)] * (len(den) - len(num))
        sos = []
        for i, (nb, da) in enumerate(zip(num, den, strict=True)):
            g = mpmath.re(k.v) if i == 0 else 1
            sos += [g * nb[0], g * nb[1], g * nb[2], *da]
        return tuple(float(c) for c in sos)


_SOS_DESIGNS = (
    (4, (0.3,), 0),
    (3, (0.5,), 0),
    (2, (0.3,), 1),
    (2, (0.2, 0.5), 2),
    (2, (0.2, 0.5), 3),
)

_SOS_DESIGNS_TEXT = (
    "Butterworth designs from this file's iirfilter reference (zeros, poles, gain) grouped "
    "into sections by hand (each conjugate pole pair, or two real poles, or one, with two "
    "zeros or one; the gain in the first section) and rounded once: lowpass order 4 at 0.3 "
    "and order 3 at 0.5 (one first-order section, b2 = a2 = 0), highpass order 2 at 0.3, "
    "bandpass and bandstop order 2 at [0.2, 0.5]"
)


def _sosfilt_parts(sos, x) -> list:
    return _sz_sosfilt(_sos_rows(_sz_vec(sos)), _sz_vec(x))


def _mp_sosfilt(sos, x):
    return _mp_doubles(_sosfilt_parts(sos, x))


def _sosfilt_scales(sos: tuple, x: tuple):
    with mpmath.workdps(30):
        return {"y": _sizes(_sosfilt_parts(sos, x))}


def _sc_sosfilt(sos: list, x: list):
    return list(sg.sosfilt(np.array(sos).reshape(-1, 6), x))


def _sosfilt_grid() -> list[tuple]:
    return [(_sos_design(*d), _lf_signal(k, 48)) for d in _SOS_DESIGNS for k in range(4)]


SOSFILT = Spec(
    name="sosfilt",
    description=(
        "Cascaded second-order sections, scipy.signal.sosfilt(sos, x): each section "
        "(b0, b1, b2, 1, a1, a2) filters the previous one's output by the transposed direct "
        "form II recursion, from a zero state. Input sos flattened row by row (6 per "
        "section). Output: y, one value per input sample"
    ),
    inputs=("sos", "x"),
    outputs=("y",),
    scale_formulas=(("y", _LF_SIZE_RULE + "; each section's output size feeds the next"),),
    scale_fn=_sosfilt_scales,
    tolerance=1e-13,
    tolerance_reason=(
        "Under rule C with the rounding size of SciPy's recursion as the scale: SciPy is "
        "within 2^-48 max(|r|, s) on the grid (tested), so 1e-13 leaves a margin of more "
        "than 25"
    ),
    grid_description=_SOS_DESIGNS_TEXT
    + "; each on 48 samples of "
    + _LF_SIGNALS_TEXT
    + " and the unit impulse",
    grid=_sosfilt_grid,
    mpmath_fn=_mp_sosfilt,
    scipy_name="scipy.signal.sosfilt",
    scipy_fn=_sc_sosfilt,
)


def _sosfiltfilt_parts(sos, x) -> list:
    return _sz_sosfiltfilt(_sz_vec(sos), _sz_vec(x))


def _mp_sosfiltfilt(sos, x):
    return _mp_doubles(_sosfiltfilt_parts(sos, x))


def _sosfiltfilt_scales(sos: tuple, x: tuple):
    with mpmath.workdps(30):
        return {"y": _sizes(_sosfiltfilt_parts(sos, x))}


def _sc_sosfiltfilt(sos: list, x: list):
    return list(sg.sosfiltfilt(np.array(sos).reshape(-1, 6), x))


def _sosfiltfilt_tags(sos: tuple, x: tuple) -> list[str]:
    """Undefined (pole) where the signal is not longer than the padding."""
    return [POLE] if len(x) <= _sos_padlen(sos) else []


def _sosfiltfilt_grid() -> list[tuple]:
    grid = [(_sos_design(*d), _lf_signal(k, 48)) for d in _SOS_DESIGNS for k in range(3)]
    sos = _sos_design(*_SOS_DESIGNS[3])  # bandpass, two sections: padding 15
    return grid + [(sos, _lf_signal(0, 15)), (sos, _lf_signal(0, 14))]


SOSFILTFILT = Spec(
    name="sosfiltfilt",
    description=(
        "Forward-backward filter with second-order sections, "
        "scipy.signal.sosfiltfilt(sos, x) (padtype 'odd'): the signal extended at each end "
        "by its odd reflection over 3 (2 n + 1 - min(#(b2 = 0), #(a2 = 0))) samples for n "
        "sections, filtered forward by sosfilt from sosfilt_zi(sos) x_ext[0], then backward "
        "from sosfilt_zi(sos) y[-1], the padding cut off. Input sos flattened row by row. "
        "Output: y, one value per input sample (none where the signal is not longer than "
        "the padding: undefined, SciPy raises ValueError)"
    ),
    inputs=("sos", "x"),
    outputs=("y",),
    scale_formulas=(
        (
            "y",
            _LF_SIZE_RULE + "; each section's output size feeds the next, and the initial "
            "states (sosfilt_zi: each section's lfilter_zi times the gains before it) carry "
            "their own sizes",
        ),
    ),
    scale_fn=_sosfiltfilt_scales,
    tolerance=1e-13,
    tolerance_reason=(
        "Under rule C with the rounding size of SciPy's recursions as the scale: SciPy is "
        "within 2^-48 max(|r|, s) on the grid (tested), so 1e-13 leaves a margin of more "
        "than 25"
    ),
    grid_description=_SOS_DESIGNS_TEXT
    + "; each on 48 samples of "
    + _LF_SIGNALS_TEXT
    + "; and the bandpass design (two sections, padding 15) on 15 and 14 decimals "
    "(tagged pole: not longer than the padding)",
    grid=_sosfiltfilt_grid,
    mpmath_fn=_mp_sosfiltfilt,
    scipy_name="scipy.signal.sosfiltfilt",
    scipy_fn=_sc_sosfiltfilt,
    input_tags=_sosfiltfilt_tags,
)


# filtfilt and lfilter on Butterworth designs: butter(n, Wn, btype) from this
# file's butter reference at the working precision (its rounding sizes are the
# coefficients' sizes), then the filter. The butterworth crate designs and
# filters in one call (Filter::new with sample rate 2, so its cutoff is Wn).

_FF_DESIGNS = (
    (1, (0.3,), 0),
    (2, (0.3,), 0),
    (4, (0.3,), 0),
    (6, (0.5,), 0),
    (2, (0.3,), 1),
    (3, (0.5,), 1),
    (4, (0.3,), 1),
    (2, (0.2, 0.5), 2),
    (3, (0.2, 0.5), 2),
    (2, (0.2, 0.5), 3),
)

_FF_DESIGNS_TEXT = (
    "Butterworth designs (n, Wn, type): lowpass (1, 0.3), (2, 0.3), (4, 0.3), (6, 0.5); "
    "highpass (2, 0.3), (3, 0.5), (4, 0.3); bandpass (2, [0.2, 0.5]), (3, [0.2, 0.5]); "
    "bandstop (2, [0.2, 0.5]) (types coded 0 lowpass, 1 highpass, 2 bandpass, 3 bandstop)"
)


def _ff_design(n, wn, btype) -> tuple[list, list]:
    return _butter_parts(n, list(wn), btype, 0)


def _lfilter_butter_parts(n, wn, btype, x) -> list:
    b, a = _ff_design(n, wn, btype)
    return _sz_lfilter(b, a, _sz_vec(x))


def _mp_lfilter_butter(n, wn, btype, x):
    return _mp_doubles(_lfilter_butter_parts(n, wn, btype, x))


def _lfilter_butter_scales(n: float, wn: tuple, btype: float, x: tuple):
    with mpmath.workdps(30):
        return {"y": _sizes(_lfilter_butter_parts(mpmath.mpf(n), wn, btype, x))}


def _sc_lfilter_butter(n: float, wn: list, btype: float, x: list):
    b, a = sg.butter(int(n), _sc_wn(wn), btype=_BTYPES[int(btype)])
    return list(sg.lfilter(b, a, x))


def _lfilter_butter_grid() -> list[tuple]:
    return [
        (float(n), wn, float(t), _lf_signal(k, 40)) for n, wn, t in _FF_DESIGNS for k in range(4)
    ]


_FF_SIZE_RULE = (
    _LF_SIZE_RULE + "; the coefficients' sizes s(b_k), s(a_k) are those of the butter "
    "reference (SciPy's design formula sequence)"
)

LFILTER_BUTTER = Spec(
    name="lfilter_butter",
    description=(
        "A Butterworth filter applied once: scipy.signal.lfilter(b, a, x) with "
        "b, a = scipy.signal.butter(n, Wn, btype) (digital). Output: y, one value per input "
        "sample"
    ),
    inputs=("n", "wn", "btype", "x"),
    outputs=("y",),
    scale_formulas=(("y", _FF_SIZE_RULE),),
    scale_fn=_lfilter_butter_scales,
    tolerance=1e-13,
    tolerance_reason=(
        "Under rule C with the rounding size of SciPy's design and recursion as the scale: "
        "SciPy is within 2^-48 max(|r|, s) on the grid (tested), so 1e-13 leaves a margin of "
        "more than 25"
    ),
    grid_description=_FF_DESIGNS_TEXT
    + "; each on 40 samples of "
    + _LF_SIGNALS_TEXT
    + " and the unit impulse",
    grid=_lfilter_butter_grid,
    mpmath_fn=_mp_lfilter_butter,
    scipy_name="scipy.signal.lfilter(*scipy.signal.butter(n, Wn, btype), x)",
    scipy_fn=_sc_lfilter_butter,
)


def _filtfilt_parts(n, wn, btype, padlen, x) -> list:
    b, a = _ff_design(n, wn, btype)
    return _sz_filtfilt(b, a, _sz_vec(x), int(padlen))


def _mp_filtfilt(n, wn, btype, padlen, x):
    return _mp_doubles(_filtfilt_parts(n, wn, btype, padlen, x))


def _filtfilt_scales(n: float, wn: tuple, btype: float, padlen: float, x: tuple):
    with mpmath.workdps(30):
        return {"y": _sizes(_filtfilt_parts(mpmath.mpf(n), wn, btype, padlen, x))}


def _sc_filtfilt(n: float, wn: list, btype: float, padlen: float, x: list):
    b, a = sg.butter(int(n), _sc_wn(wn), btype=_BTYPES[int(btype)])
    return list(sg.filtfilt(b, a, x, padlen=int(padlen)))


def _filtfilt_tags(n: float, wn: tuple, btype: float, padlen: float, x: tuple) -> list[str]:
    """Undefined (pole) where the signal is not longer than the padding."""
    return [POLE] if len(x) <= padlen else []


def _filtfilt_grid() -> list[tuple]:
    grid = []
    for n, wn, t in _FF_DESIGNS:
        order = n * (2 if t >= 2 else 1)
        for pad in (3 * order, 3 * (order + 1)):
            grid += [(float(n), wn, float(t), float(pad), _lf_signal(k, 40)) for k in range(3)]
    low2 = (2.0, (0.3,), 0.0)
    grid.append((*low2, 0.0, _lf_signal(0, 40)))
    grid += [(*low2, 6.0, _lf_signal(0, m)) for m in (7, 6, 5)]
    return grid


FILTFILT = Spec(
    name="filtfilt",
    description=(
        "Forward-backward Butterworth filter, scipy.signal.filtfilt(b, a, x, padlen) with "
        "b, a = scipy.signal.butter(n, Wn, btype) (padtype 'odd', method 'pad'): the signal "
        "extended at each end by its odd reflection over padlen samples, filtered forward "
        "by lfilter from lfilter_zi(b, a) x_ext[0], then backward from lfilter_zi(b, a) "
        "y[-1], the padding cut off. Output: y, one value per input sample (none where the "
        "signal is not longer than padlen: undefined, SciPy raises ValueError)"
    ),
    inputs=("n", "wn", "btype", "padlen", "x"),
    outputs=("y",),
    scale_formulas=(
        (
            "y",
            _FF_SIZE_RULE + "; the initial states (lfilter_zi times the first sample) carry "
            "their own sizes",
        ),
    ),
    scale_fn=_filtfilt_scales,
    tolerance=1e-13,
    tolerance_reason=(
        "Under rule C with the rounding size of SciPy's design and recursions as the scale: "
        "SciPy is within 2^-48 max(|r|, s) on the grid (tested), so 1e-13 leaves a margin of "
        "more than 25"
    ),
    grid_description=_FF_DESIGNS_TEXT + "; each with padlen 3 N (the butterworth crate's "
    "default) and 3 (N + 1) (SciPy's default) for the filter's order N (2 n for band "
    "filters), on 40 samples of " + _LF_SIGNALS_TEXT + "; butter(2, 0.3) with padlen 0 on "
    "40 decimals, and with padlen 6 on 7, 6 and 5 decimals (6 and 5 tagged pole: not longer "
    "than padlen)",
    grid=_filtfilt_grid,
    mpmath_fn=_mp_filtfilt,
    scipy_name="scipy.signal.filtfilt(*scipy.signal.butter(n, Wn, btype), x, padlen=padlen)",
    scipy_fn=_sc_filtfilt,
    input_tags=_filtfilt_tags,
)


# Savitzky-Golay filter (scipy.signal.savgol_filter). Every output element is
# the deriv-th derivative, divided by delta^deriv, of the least-squares
# polynomial of degree polyorder through a window of the (extended) signal:
# centred on the element for modes mirror, constant, nearest and wrap (the
# extension of ndimage.convolve1d), and for mode interp also at the first and
# last window_length // 2 elements, where the polynomial fitted to the first
# or last window_length samples is evaluated at the element's position. The
# reference computes these weights exactly in rationals (the normal equations
# solved by Gauss-Jordan elimination) from the exact double inputs.

_SG_MODES = ("interp", "mirror", "constant", "nearest", "wrap")


def _frac_inverse(m: list[list[Fraction]]) -> list[list[Fraction]]:
    """The exact inverse of a nonsingular square matrix (Gauss-Jordan)."""
    n = len(m)
    aug = [[*row, *(Fraction(int(i == j)) for j in range(n))] for i, row in enumerate(m)]
    for col in range(n):
        piv = next(r for r in range(col, n) if aug[r][col] != 0)
        aug[col], aug[piv] = aug[piv], aug[col]
        p = aug[col][col]
        aug[col] = [v / p for v in aug[col]]
        for r in range(n):
            if r != col and aug[r][col] != 0:
                f = aug[r][col]
                aug[r] = [v - f * w for v, w in zip(aug[r], aug[col], strict=True)]
    return [row[n:] for row in aug]


def _sg_weights(positions: list[int], order: int, deriv: int, t0: Fraction) -> list[Fraction]:
    """Weights e with sum_j e_j x_j the deriv-th derivative at t0 of the
    least-squares polynomial of degree `order` through (positions_j, x_j)."""
    m = order + 1
    v = [[Fraction(t) ** k for k in range(m)] for t in positions]
    gram = [[sum(row[i] * row[j] for row in v) for j in range(m)] for i in range(m)]
    inv = _frac_inverse(gram)
    d = [
        Fraction(math.factorial(k) // math.factorial(k - deriv)) * t0 ** (k - deriv)
        if k >= deriv
        else Fraction(0)
        for k in range(m)
    ]
    u = [sum(d[k] * inv[k][i] for k in range(m)) for i in range(m)]
    return [sum(u[i] * row[i] for i in range(m)) for row in v]


def _sg_index(i: int, n: int, mode: str) -> int | None:
    """ndimage's extension of index i into 0 .. n - 1 (None: the constant)."""
    if 0 <= i < n:
        return i
    if mode == "constant":
        return None
    if mode == "nearest":
        return min(max(i, 0), n - 1)
    if mode == "wrap":
        return i % n
    period = 2 * (n - 1)  # mirror: d c b | a b c d | c b a
    i %= period
    return i if i < n else period - i


def _sg_terms(n: int, window: int, order: int, deriv: int, mode: str) -> list[list[tuple]]:
    """For each output, the terms (sample index, or None for cval; weight) of
    savgol_filter's weighted sum before the division by delta^deriv. A
    sample that the extension repeats in one window appears once per
    occurrence, as SciPy's convolution adds it."""
    half = window // 2
    centre = _sg_weights(list(range(-half, half + 1)), order, deriv, Fraction(0))
    out = []
    for i in range(n):
        if mode == "interp" and not half <= i < n - half:
            start = 0 if i < half else n - window
            edge = _sg_weights(list(range(window)), order, deriv, Fraction(i - start))
            out.append([(start + j, e) for j, e in enumerate(edge)])
        else:
            ext = "constant" if mode == "interp" else mode
            out.append(
                [
                    (_sg_index(i + j, n, ext), e)
                    for j, e in zip(range(-half, half + 1), centre, strict=True)
                ]
            )
    return out


def _sg_args(window, order, deriv, delta, mode, cval, x):
    window, order, deriv, mode = int(window), int(order), int(deriv), int(mode)
    if not (window % 2 == 1 and 0 <= order < window and deriv >= 0 and 0 <= mode < 5):
        raise ValueError(f"bad savgol_filter inputs {window}, {order}, {deriv}, {mode}")
    if _SG_MODES[mode] == "interp" and window > len(x):
        raise ValueError("savgol_filter: mode interp needs window_length <= len(x)")
    xs = [Fraction(float(v)) for v in x]
    return window, order, deriv, Fraction(float(delta)), _SG_MODES[mode], Fraction(float(cval)), xs


def _sg_exact(window, order, deriv, delta, mode, cval, x) -> tuple[list, list]:
    """The exact outputs and their rounding sizes (sum of |weight| |sample|
    over the terms, cval for the constant's, over delta^deriv), as fractions."""
    window, order, deriv, delta, mode, cval, xs = _sg_args(
        window, order, deriv, delta, mode, cval, x
    )
    scale = delta**deriv
    ys, ss = [], []
    for terms in _sg_terms(len(xs), window, order, deriv, mode):
        vals = [(e, cval if idx is None else xs[idx]) for idx, e in terms]
        ys.append(sum(e * v for e, v in vals) / scale)
        ss.append(sum(abs(e * v) for e, v in vals) / scale)
    return ys, ss


def _mp_savgol_filter(window, order, deriv, delta, mode, cval, x):
    return [_mp_frac(y) for y in _sg_exact(window, order, deriv, delta, mode, cval, x)[0]]


def _savgol_filter_scales(window, order, deriv, delta, mode, cval, x: tuple):
    return {"y": [float(s) for s in _sg_exact(window, order, deriv, delta, mode, cval, x)[1]]}


def _sc_savgol_filter(window, order, deriv, delta, mode, cval, x: list):
    return list(
        sg.savgol_filter(
            np.array(x),
            int(window),
            int(order),
            deriv=int(deriv),
            delta=delta,
            mode=_SG_MODES[int(mode)],
            cval=cval,
        )
    )


_SG_CONFIGS = (
    (5, 2, 0, 1.0),
    (5, 2, 1, 1.0),
    (5, 2, 1, 0.25),
    (9, 2, 0, 1.0),
    (7, 3, 0, 1.0),
    (7, 3, 2, 0.5),
    (11, 2, 0, 1.0),
    (3, 1, 0, 1.0),
    (7, 0, 0, 1.0),
    (5, 4, 0, 1.0),
    (5, 2, 3, 1.0),
)


def _savgol_filter_grid() -> list[tuple]:
    grid = []
    for w, p, d, delta in _SG_CONFIGS:
        for mode in range(5):
            cval = 2.5 if mode == 2 else 0.0
            grid.append((float(w), float(p), float(d), delta, float(mode), cval, _lf_signal(0, 21)))
    for w, p, d, delta in _SG_CONFIGS[:3]:
        for mode in range(5):
            cval = 2.5 if mode == 2 else 0.0
            grid.append((float(w), float(p), float(d), delta, float(mode), cval, _lf_signal(2, 21)))
    return grid


SAVGOL_FILTER = Spec(
    name="savgol_filter",
    description=(
        "Savitzky-Golay filter, scipy.signal.savgol_filter(x, window_length, polyorder, "
        "deriv, delta, mode, cval): each output is the deriv-th derivative, over "
        "delta^deriv, of the least-squares polynomial of degree polyorder through the "
        "window_length samples centred on it, the signal extended as ndimage.convolve1d "
        "does (modes mirror, constant with cval, nearest, wrap); mode interp instead fits "
        "the first and last window_length samples and evaluates those polynomials at the "
        "first and last window_length // 2 positions. Modes coded 0 interp, 1 mirror, "
        "2 constant, 3 nearest, 4 wrap. Output: y, one value per input sample"
    ),
    inputs=("window", "polyorder", "deriv", "delta", "mode", "cval", "x"),
    outputs=("y",),
    scale_formulas=(
        (
            "y",
            (
                "s_i = sum_t |w_t| |v_t| / delta^deriv over the terms w_t v_t of output i's "
                "weighted sum (v_t a sample of the extended signal, or cval; a sample the "
                "extension repeats counted once per term): the size of the sum, weights computed "
                "exactly in rationals"
            ),
        ),
    ),
    scale_fn=_savgol_filter_scales,
    tolerance=1e-13,
    tolerance_reason=(
        "Under rule C with the size of the weighted sum as the scale: SciPy (weights by "
        "least squares, edges by polyfit) is within 2^-48 max(|r|, s) on the grid (tested), "
        "so 1e-13 leaves a margin of more than 25"
    ),
    grid_description=(
        "(window_length, polyorder, deriv, delta) = (5, 2, 0, 1), (5, 2, 1, 1), "
        "(5, 2, 1, 0.25), (9, 2, 0, 1), (7, 3, 0, 1), (7, 3, 2, 0.5), (11, 2, 0, 1), "
        "(3, 1, 0, 1), (7, 0, 0, 1) (moving average), (5, 4, 0, 1) (the identity) and "
        "(5, 2, 3, 1) (deriv > polyorder: zeros), each in the five modes (cval 2.5 for "
        "constant, else 0) on 21 decimals ((104729 j + 17) mod 997 - 500) / 1000; the first "
        "three also on the ramp j/4 (21 samples)"
    ),
    grid=_savgol_filter_grid,
    mpmath_fn=_mp_savgol_filter,
    scipy_name="scipy.signal.savgol_filter",
    scipy_fn=_sc_savgol_filter,
)


# Median filter (scipy.signal.medfilt on a 2-D array, square kernel, zero
# padding). Each output is the middle value of the k x k neighbourhood of
# doubles: an exact output.


def _medfilt_exact(rows, cols, k, x) -> list[float]:
    rows, cols, k = int(rows), int(cols), int(k)
    if k % 2 != 1 or rows * cols != len(x) or rows < 1 or cols < 1:
        raise ValueError(f"bad medfilt inputs {rows}, {cols}, {k}")
    xs = [float(v) for v in x]
    h = k // 2
    out = []
    for r in range(rows):
        for c in range(cols):
            window = [
                xs[i * cols + j] if 0 <= i < rows and 0 <= j < cols else 0.0
                for i in range(r - h, r + h + 1)
                for j in range(c - h, c + h + 1)
            ]
            out.append(sorted(window)[len(window) // 2])
    return out


def _mp_medfilt(rows, cols, k, x):
    return [mpmath.mpf(v) for v in _medfilt_exact(rows, cols, k, x)]


def _sc_medfilt(rows: float, cols: float, k: float, x: list):
    a = np.array(x).reshape(int(rows), int(cols))
    return list(sg.medfilt(a, int(k)).ravel())


def _medfilt_signal(n: int, seed: int) -> tuple[float, ...]:
    """Decimals in [-0.5, 0.5) with repeats; no zeros, so a zero in the output
    comes from the padding."""
    out = []
    for j in range(n):
        v = ((7919 * j + seed) % 211 - 105) / 100
        out.append(v if v != 0 else 1.25)
    return tuple(out)


def _medfilt_grid() -> list[tuple]:
    shapes = (
        (1, 9, 3),
        (5, 5, 1),
        (5, 5, 3),
        (5, 5, 5),
        (6, 8, 3),
        (6, 8, 5),
        (6, 8, 7),
        (7, 4, 3),
        (10, 10, 7),
        (9, 12, 9),
        (3, 3, 7),
    )
    return [
        (float(r), float(c), float(k), _medfilt_signal(r * c, 31 * r + c)) for r, c, k in shapes
    ]


MEDFILT = Spec(
    name="medfilt",
    description=(
        "Median filter, scipy.signal.medfilt(x, kernel_size=k) on a rows x cols array with a "
        "square k x k kernel: each output is the middle value of the k^2 samples around it, "
        "outside the array counted as 0. Input x flattened row by row. Output: y, flattened "
        "the same way (exact: a median is one of the samples)"
    ),
    inputs=("rows", "cols", "k", "x"),
    outputs=("y",),
    exact_outputs=("y",),
    tolerance=1e-13,
    tolerance_reason="Exact output (rule C): the median is one of the input doubles or 0",
    grid_description=(
        "(rows, cols, k) = (1, 9, 3), (5, 5, 1), (5, 5, 3), (5, 5, 5), (6, 8, 3), (6, 8, 5), "
        "(6, 8, 7), (7, 4, 3), (10, 10, 7), (9, 12, 9) and (3, 3, 7) (kernel larger than the "
        "array), on the decimals ((7919 j + 31 rows + cols) mod 211 - 105) / 100 with 0 "
        "replaced by 1.25 (repeats included)"
    ),
    grid=_medfilt_grid,
    mpmath_fn=_mp_medfilt,
    scipy_name="scipy.signal.medfilt",
    scipy_fn=_sc_medfilt,
)


# Resampling (roadmap step 3, part 86; rule C in docs/conventions.md).
#
# Fourier resampling, scipy.signal.resample(x, num) with no window: the real
# DFT of x keeps the m = min(n, num) lowest frequencies (bins 0 to m // 2); when
# m is even and num != n the bin m/2 has no partner, so SciPy doubles it when
# downsampling (it unites the bin pair +-m/2 into the output's Nyquist bin) and
# halves it when upsampling (it splits the input's Nyquist bin into a pair);
# then the inverse real DFT of length num, times num / n. For real x this is
#   y_q = (1/n) sum_j x_j D(q/num - j/n),
#   D(t) = 1 + sum_{k=1}^{K} 2 cos(2 pi k t) + [m even] c cos(2 pi (m/2) t),
# with K = (m - 1) // 2 and c = 2 (num < n) or 1 (num >= n). The argument
# k t is a rational number, so the cosines are taken of exact multiples of pi
# (cospi), and the sum over j is exact (fsum). The direct complex DFT route of
# SciPy's other branch (fft, bin copy, ifft) tests this in
# reference/tests/test_functions.py.


def _resample_args(x, num) -> tuple[int, int]:
    n, m = len(x), int(num)
    if n == 0 or m != num or m < 1:
        raise ValueError(f"resample: bad inputs n = {n}, num = {num}")
    return n, m


def _resample_kernel(n: int, num: int) -> list[tuple[int, int]]:
    """The bins of D(t) as (k, weight) pairs, k = 0 first (see above)."""
    m = min(n, num)
    bins = [(0, 1)] + [(k, 2) for k in range(1, (m - 1) // 2 + 1)]
    if m % 2 == 0:
        bins.append((m // 2, 2 if num < n else 1))
    return bins


def _resample_terms(n: int, num: int) -> list[list[mpmath.mpf]]:
    """terms[q][j] = D(q/num - j/n) at the working precision. D depends on
    r = (q n - j num) / g mod L only (g = gcd(n, num), L = lcm(n, num), the
    angle theta = 2 pi r / L), so each value is computed once. The paired bins
    are summed in closed form (Lagrange): sum_{k=1}^{K} cos(k theta) =
    sin(K theta / 2) cos((K + 1) theta / 2) / sin(theta / 2), and K at r = 0."""
    lcm = n * num // math.gcd(n, num)
    bins = _resample_kernel(n, num)
    paired = (min(n, num) - 1) // 2  # bins 1 .. K, weight 2
    last = bins[1 + paired :]  # the unpaired bin m/2, if any
    cache: dict[int, mpmath.mpf] = {}

    def pi_times(num_: int, r: int) -> mpmath.mpf:
        # The argument num_ r / L as an exact fraction, reduced mod 2.
        return _mp(Fraction((num_ * r) % (2 * lcm), lcm))

    def d(r: int) -> mpmath.mpf:
        if r not in cache:
            if r == 0:
                total = mpmath.mpf(1 + 2 * paired)
            else:
                total = 1 + 2 * (
                    mpmath.sinpi(pi_times(paired, r))
                    * mpmath.cospi(pi_times(paired + 1, r))
                    / mpmath.sinpi(pi_times(1, r))
                )
            for k, w in last:
                total += w * mpmath.cospi(pi_times(2 * k, r))
            cache[r] = total
        return cache[r]

    g = n * num // lcm
    return [[d(((q * n - j * num) // g) % lcm) for j in range(n)] for q in range(num)]


def _resample_parts(x: list, num) -> list[_Sized]:
    n, num = _resample_args(x, num)
    size = mpmath.fsum(abs(mpmath.mpf(v)) for v in x)
    out = []
    for row in _resample_terms(n, num):
        v = mpmath.fsum(mpmath.mpf(xj) * dj for xj, dj in zip(x, row, strict=True)) / n
        out.append(_Sized(v, size))
    return out


def _mp_resample(x: list, num):
    # An exact zero of the definition (an impulse upsampled to a sample time, the
    # alternating signal downsampled) is left as a residue of about 10^-dps of
    # sum |x|: flushed to 0 as in the filter designs (_flush).
    return _mp_doubles(_resample_parts(x, num))


def _sc_resample(x: list[float], num: float):
    return list(sg.resample(np.array(x, dtype=float), int(num)))


def _resample_scales(x: tuple[float, ...], num: float):
    # sum |x_k| in exact rational arithmetic, rounded once (as for hilbert).
    total = float(sum(Fraction(v) for v in map(abs, x)))
    return {"y": [total] * int(num)}


# (n, num): up and down, odd and even n and num, num a multiple of n and not,
# and num = n (the identity, through two FFTs).
_RESAMPLE_PAIRS = (
    (1, 3), (2, 3), (2, 5), (3, 2), (3, 7), (4, 2), (4, 3), (4, 6), (4, 7), (5, 8), (6, 4),
    (7, 7), (8, 3), (8, 5), (8, 8), (8, 12), (9, 4), (9, 16), (16, 7), (16, 24), (17, 10),
    (17, 32), (32, 13), (33, 20),
)  # fmt: skip


def _resample_grid() -> list[tuple]:
    seen, grid = set(), []
    for n, num in _RESAMPLE_PAIRS:
        for x in _hilbert_signals(n):
            if (x, num) not in seen:
                seen.add((x, num))
                grid.append((x, float(num)))
    return grid


RESAMPLE = Spec(
    name="resample",
    description=(
        "Fourier resampling, scipy.signal.resample(x, num) with no window: the real DFT of x "
        "keeps bins 0 to m // 2 with m = min(n, num); for even m and num != n the bin m/2 is "
        "doubled (downsampling: the pair +-m/2 united in the output's Nyquist bin) or halved "
        "(upsampling: the input's Nyquist bin split into a pair); then the inverse real DFT of "
        "length num, times num / n. Output: y (num samples). mpmath route: "
        "y_q = (1/n) sum_j x_j D(q/num - j/n) with D(t) = 1 + sum_k 2 cos(2 pi k t) over the "
        "paired bins plus the unpaired bin's term, cosines of exact rational multiples of pi"
    ),
    inputs=("x", "num"),
    outputs=("y",),
    scale_formulas=(
        (
            "y",
            (
                "sum_k |x_k| for every element: each bin of the real DFT and each sample of its "
                "inverse is a sum of all the inputs with weights of modulus at most 1, and the "
                "kept bins are at most n, so a sound double evaluation (two FFTs) errs by a "
                "small multiple of 2^-53 times this, also where y_q is small or 0 (tested)"
            ),
        ),
    ),
    scale_fn=_resample_scales,
    tolerance=1e-13,
    tolerance_reason=(
        "Under rule C (|v - r| <= T max(|r|, s)): with the scale, SciPy's FFT evaluation is "
        "within 2^-48 max(|r|, s) on the grid and on random signals of lengths up to 300 "
        "resampled up and down, also with a large offset (tested), so 1e-13, the tolerance "
        "used where the conditioning is about 1, leaves a margin of more than 25"
    ),
    grid_description=(
        "(n, num) = (1, 3), (2, 3), (2, 5), (3, 2), (3, 7), (4, 2), (4, 3), (4, 6), (4, 7), "
        "(5, 8), (6, 4), (7, 7), (8, 3), (8, 5), (8, 8), (8, 12), (9, 4), (9, 16), (16, 7), "
        "(16, 24), (17, 10), (17, 32), (32, 13), (33, 20): up and down, odd and even lengths, "
        "and num = n; at each length the hilbert grid's signals (impulse, ramp, alternating, "
        "constant, whole numbers, decimals, decimals times 2^996 and 2^-1000), signals that "
        "coincide at lengths 1 and 2 once"
    ),
    grid=_resample_grid,
    mpmath_fn=_mp_resample,
    scipy_name="scipy.signal.resample",
    scipy_fn=_sc_resample,
)


# Polyphase resampling, scipy.signal.resample_poly(x, up, down) with its default
# filter (window ('kaiser', 5.0)) and zero padding: after up and down are divided
# by their gcd, the filter is h = up * firwin(2 L + 1, 1 / max(up, down),
# window=('kaiser', 5.0)) with L = 10 max(up, down) (the cutoff the double
# 1. / max(up, down)), and the output is the upsampled signal filtered and taken at
# the filter's centre:
#   y_q = sum_j x_j h[q down + L - up j]   (q = 0 .. ceil(n up / down) - 1,
# terms with the index outside 0 .. 2L left out). The taps are firwin's steps in
# mpmath (sinc, the Kaiser window from the exact sample position, the scaling to
# a DC gain of 1), carried as _Sized values; the sum is exact (fsum), so terms
# that cancel by the filter's symmetry cancel exactly. up = down = 1 returns x.


_RESAMPLE_POLY_BETA = 5.0  # SciPy's default window ('kaiser', 5.0)


def _kaiser_pairs(length: int, beta: float) -> list[tuple[mpmath.mpf, mpmath.mpf]]:
    """The symmetric Kaiser window as (value, scale) pairs: the get_window
    kaiser rule (I0(beta sqrt(1 - x^2)) / I0(beta) at the exact position x, its
    scale |w| (1 + t I1(t)/I0(t))) with this beta."""
    if length == 1:
        return [(mpmath.mpf(1), mpmath.mpf(1))]
    b = mpmath.mpf(beta)
    out = []
    for i in range(length):
        x = Fraction(2 * i, length - 1) - 1
        q = 1 - x * x
        t = b * mpmath.sqrt(_mp(q))
        v = mpmath.besseli(0, t) / mpmath.besseli(0, b)
        out.append((v, abs(v) * (1 + t * mpmath.besseli(1, t) / mpmath.besseli(0, t))))
    return out


def _resample_poly_args(x, up, down) -> tuple[int, int]:
    u, d = int(up), int(down)
    if len(x) == 0 or u != up or d != down or u < 1 or d < 1:
        raise ValueError(f"resample_poly: bad inputs n = {len(x)}, up = {up}, down = {down}")
    g = math.gcd(u, d)
    return u // g, d // g


def _resample_poly_taps(up: int, down: int) -> list[_Sized]:
    """h = up * firwin(2 L + 1, 1/max, window=('kaiser', beta)), L = 10 max."""
    rate = max(up, down)
    half = 10 * rate
    fc = _Sized(mpmath.mpf(1.0 / rate))  # SciPy's cutoff is the double 1. / max_rate
    h = []
    for i, (w, ws) in enumerate(_kaiser_pairs(2 * half + 1, _RESAMPLE_POLY_BETA)):
        mm = mpmath.mpf(i - half)
        h.append(fc * _sz_sinc(fc * mm, fc.v * mm) * _Sized(w, ws))
    total = _Sized(mpmath.fsum(t.v for t in h), mpmath.fsum(t.s for t in h))
    return [(t / total) * up for t in h]


def _resample_poly_parts(x: list, up, down) -> list[_Sized]:
    u, d = _resample_poly_args(x, up, down)
    n = len(x)
    if u == d == 1:
        return [_Sized(mpmath.mpf(v)) for v in x]
    h = _resample_poly_taps(u, d)
    half = (len(h) - 1) // 2
    n_out = -(-n * u // d)
    out = []
    for q in range(n_out):
        terms = [
            (mpmath.mpf(xj), h[q * d + half - u * j])
            for j, xj in enumerate(x)
            if 0 <= q * d + half - u * j < len(h)
        ]
        v = mpmath.fsum(xj * t.v for xj, t in terms)
        s = mpmath.fsum(abs(xj) * t.s for xj, t in terms)
        out.append(_Sized(v, s))
    return out


def _mp_resample_poly(x: list, up, down):
    return _mp_doubles(_resample_poly_parts(x, up, down))


def _sc_resample_poly(x: list[float], up: float, down: float):
    return list(sg.resample_poly(np.array(x, dtype=float), int(up), int(down)))


def _resample_poly_scales(x: tuple[float, ...], up: float, down: float):
    with mpmath.workdps(30):
        return {"y": _sizes(_resample_poly_parts([mpmath.mpf(v) for v in x], up, down))}


# (up, down): integer up and down factors, rational ratios both ways, a pair with
# a common factor (4, 2 -> 2, 1) and the identity.
_RESAMPLE_POLY_PAIRS = (
    (1, 1), (2, 1), (3, 1), (4, 2), (1, 2), (1, 3), (3, 2), (2, 3), (4, 3), (5, 3), (2, 5),
)  # fmt: skip
_RESAMPLE_POLY_LENGTHS = (1, 3, 8, 17)


def _resample_poly_grid() -> list[tuple]:
    seen, grid = set(), []
    for up, down in _RESAMPLE_POLY_PAIRS:
        for n in _RESAMPLE_POLY_LENGTHS:
            for x in _hilbert_signals(n):
                if (x, up, down) not in seen:
                    seen.add((x, up, down))
                    grid.append((x, float(up), float(down)))
    return grid


RESAMPLE_POLY = Spec(
    name="resample_poly",
    description=(
        "Polyphase resampling, scipy.signal.resample_poly(x, up, down) with the default "
        "window ('kaiser', 5.0) and zero padding: up and down divided by their gcd, the filter "
        "h = up firwin(2 L + 1, 1/max(up, down), window=('kaiser', 5.0)) with L = 10 "
        "max(up, down), and y_q = sum_j x_j h[q down + L - up j] for q = 0 .. ceil(n up / "
        "down) - 1 (taps outside the filter left out); up = down = 1 returns x. Output: y. "
        "mpmath route: firwin's steps (sinc at the double cutoff, the Kaiser window at the "
        "exact sample position, scaled to a DC gain of 1), then the sum, exactly"
    ),
    inputs=("x", "up", "down"),
    outputs=("y",),
    scale_formulas=(
        (
            "y",
            (
                "sum_j |x_j| size(h[q down + L - up j]), with each tap's rounding size from "
                "firwin's formula sequence (sinc as sin(pi x)/(pi x), the Kaiser window's scale "
                "as in get_window, the scaling sum) as for firwin: a sound double evaluation "
                "errs by a small multiple of 2^-53 times this (tested)"
            ),
        ),
    ),
    scale_fn=_resample_poly_scales,
    tolerance=1e-13,
    tolerance_reason=(
        "Under rule C with the rounding size as the scale: SciPy is within 2^-48 max(|r|, s) "
        "on the grid and on random signals up to length 200 (tested), so 1e-13 leaves a "
        "margin of more than 25"
    ),
    grid_description=(
        "(up, down) = (1, 1), (2, 1), (3, 1), (4, 2), (1, 2), (1, 3), (3, 2), (2, 3), (4, 3), "
        "(5, 3), (2, 5); lengths 1, 3, 8 and 17 with the hilbert grid's signals (impulse, ramp, "
        "alternating, constant, whole numbers, decimals, decimals times 2^996 and 2^-1000), "
        "signals that coincide at length 1 once"
    ),
    grid=_resample_poly_grid,
    mpmath_fn=_mp_resample_poly,
    scipy_name="scipy.signal.resample_poly",
    scipy_fn=_sc_resample_poly,
)

# Convolution and cross-correlation (roadmap step 3, part 87; rule C):
# scipy.signal.convolve, correlate and fftconvolve on 1-D and 2-D real arrays,
# modes "full", "same" and "valid". The definition is a finite sum of products
# of the input doubles, so the reference is computed in exact fractions and
# rounded once: the full convolution
#   y[i] = sum_k x[k] h[i - k]   (index tuples, terms with i - k outside h left out),
# correlate(x, h) = convolve(x, h reversed along every axis) (real inputs), and
# the modes as SciPy defines them: "same" is the full output's centre with x's
# shape, starting at (len_full - len_x) // 2 along each axis; "valid" keeps the
# positions where h lies inside x, starting at len_h - 1 (only when x is at
# least as large as h along every axis; see the grid). Outputs are flattened
# row by row (C order), as are the inputs. An exact zero (the alternating
# signal against [0.5, 0.5]) stays an exact zero at every precision.

_CONV_MODES = ("full", "same", "valid")

# 1-D kernels: one tap, a two-tap mean, a second difference in inexact
# decimals, the third difference in whole numbers, and seven decimals.
_CONV_KERNELS_1D = (
    (0.75,),
    (0.5, 0.5),
    (0.1, -0.2, 0.1),
    (1.0, -3.0, 3.0, -1.0),
    (0.31, -0.12, 0.85, -0.47, 0.06, 0.93, -0.28),
)

# 2-D kernels as (shape, values row by row): a one-tap scale, a 2 x 2 mean,
# the five-point Laplacian, and decimals in 2 x 3, 3 x 1 and 4 x 4.
_CONV_KERNELS_2D = (
    ((1, 1), (1.5,)),
    ((2, 2), (0.25, 0.25, 0.25, 0.25)),
    ((3, 3), (0.0, 1.0, 0.0, 1.0, -4.0, 1.0, 0.0, 1.0, 0.0)),
    ((2, 3), (0.3, -0.7, 0.2, 0.9, -0.1, 0.4)),
    ((3, 1), (0.6, -0.35, 0.15)),
    ((4, 4), (0.11, -0.52, 0.37, 0.08, -0.29, 0.64, -0.13, 0.45,
              0.21, -0.06, 0.58, -0.41, 0.33, 0.17, -0.74, 0.02)),
)  # fmt: skip

_CONV_LENGTHS_1D = (1, 3, 8, 17, 33)
_CONV_SHAPES_2D = ((3, 4), (5, 5), (6, 8), (2, 9))


def _conv_index(shape: tuple[int, ...]) -> list[tuple[int, ...]]:
    return list(itertools.product(*(range(n) for n in shape)))


def _conv_args(x_shape, x, h_shape, h, mode):
    """The inputs as (shape, {index: Fraction}) pairs and the mode's name."""
    xs = tuple(int(v) for v in x_shape)
    hs = tuple(int(v) for v in h_shape)
    if len(xs) != len(hs) or math.prod(xs) != len(x) or math.prod(hs) != len(h):
        raise ValueError(f"convolve: shapes {xs}, {hs} do not fit {len(x)}, {len(h)} values")
    # The inputs are exact doubles (mpmath numbers from the generator).
    xd = {i: Fraction(float(v)) for i, v in zip(_conv_index(xs), x, strict=True)}
    hd = {i: Fraction(float(v)) for i, v in zip(_conv_index(hs), h, strict=True)}
    return xs, xd, hs, hd, _CONV_MODES[int(mode)]


def _conv_window(xs, hs, mode) -> list[range]:
    """The output's positions in the full convolution, per axis."""
    out = []
    for n, k in zip(xs, hs, strict=True):
        full = n + k - 1
        if mode == "full":
            out.append(range(full))
        elif mode == "same":
            start = (full - n) // 2
            out.append(range(start, start + n))
        else:
            if k > n:
                raise ValueError("convolve: valid mode needs x at least as large as h")
            out.append(range(k - 1, n))
    return out


def _conv_terms(x_shape, x, h_shape, h, mode, reverse):
    """For every output element, its exact value and its sum of |terms|.
    reverse=False is correlation (the kernel is not flipped)."""
    xs, xd, hs, hd, name = _conv_args(x_shape, x, h_shape, h, mode)
    if not reverse:
        hd = {tuple(k - 1 - j for k, j in zip(hs, i, strict=True)): v for i, v in hd.items()}
    values, sizes = [], []
    for i in itertools.product(*_conv_window(xs, hs, name)):
        total, size = Fraction(0), Fraction(0)
        for k, xv in xd.items():
            j = tuple(a - b for a, b in zip(i, k, strict=True))
            hv = hd.get(j)
            if hv is not None:
                total += xv * hv
                size += abs(xv * hv)
        values.append(total)
        sizes.append(size)
    return values, sizes


def _mp_convolve(x_shape, x, h_shape, h, mode):
    return [_mp(v) for v in _conv_terms(x_shape, x, h_shape, h, mode, True)[0]]


def _mp_correlate(x_shape, x, h_shape, h, mode):
    return [_mp(v) for v in _conv_terms(x_shape, x, h_shape, h, mode, False)[0]]


def _sc_conv_arrays(x_shape, x, h_shape, h):
    xs = tuple(int(v) for v in x_shape)
    hs = tuple(int(v) for v in h_shape)
    return np.array(x, dtype=float).reshape(xs), np.array(h, dtype=float).reshape(hs)


def _sc_convolve(x_shape, x, h_shape, h, mode):
    a, b = _sc_conv_arrays(x_shape, x, h_shape, h)
    return list(sg.convolve(a, b, mode=_CONV_MODES[int(mode)]).ravel())


def _sc_correlate(x_shape, x, h_shape, h, mode):
    a, b = _sc_conv_arrays(x_shape, x, h_shape, h)
    return list(sg.correlate(a, b, mode=_CONV_MODES[int(mode)]).ravel())


def _sc_fftconvolve(x_shape, x, h_shape, h, mode):
    a, b = _sc_conv_arrays(x_shape, x, h_shape, h)
    return list(sg.fftconvolve(a, b, mode=_CONV_MODES[int(mode)]).ravel())


def _convolve_scales(x_shape, x, h_shape, h, mode):
    # The sum of |x[k] h[i - k]| over the terms of each element, exactly,
    # rounded once: the size of a direct sum's rounding.
    return {"y": [float(s) for s in _conv_terms(x_shape, x, h_shape, h, mode, True)[1]]}


def _correlate_scales(x_shape, x, h_shape, h, mode):
    return {"y": [float(s) for s in _conv_terms(x_shape, x, h_shape, h, mode, False)[1]]}


def _fft_conv_scale(x, h) -> float:
    """min(|x|_2 |h|_1, |x|_1 |h|_2): both bound the rounding of an FFT
    convolution of every element, up to a small multiple of 2^-53."""
    with mpmath.workdps(30):
        l1x = _mp(sum((abs(Fraction(v)) for v in x), Fraction(0)))
        l1h = _mp(sum((abs(Fraction(v)) for v in h), Fraction(0)))
        l2x = mpmath.sqrt(_mp(sum((Fraction(v) ** 2 for v in x), Fraction(0))))
        l2h = mpmath.sqrt(_mp(sum((Fraction(v) ** 2 for v in h), Fraction(0))))
        return float(min(l2x * l1h, l1x * l2h))


def _fftconvolve_scales(x_shape, x, h_shape, h, mode):
    n = len(_conv_terms(x_shape, x, h_shape, h, mode, True)[0])
    return {"y": [_fft_conv_scale(x, h)] * n}


def _conv_decimals_2d(rows: int, cols: int) -> tuple[float, ...]:
    """Decimals in [-1.05, 1.05], the medfilt grid's pattern."""
    return tuple(((7919 * j + 31 * rows + cols) % 211 - 105) / 100 for j in range(rows * cols))


def _conv_grid() -> list[tuple]:
    """Shared by convolve, correlate and fftconvolve: "full" on every 1-D
    signal of the hilbert grid at the lengths above with every kernel; "same"
    and "valid" on the ramp, whole numbers and decimals; every mode on the 2-D
    arrays. "valid" only where x is at least as large as h along every axis
    (the crate refuses the rest; SciPy swaps the inputs in 1-D)."""
    seen, grid = set(), []

    def add(xs, x, hs, h, mode):
        if mode == 2 and any(k > n for n, k in zip(xs, hs, strict=True)):
            return
        key = (xs, x, hs, h, mode)
        if key not in seen:
            seen.add(key)
            grid.append((tuple(map(float, xs)), x, tuple(map(float, hs)), h, float(mode)))

    for n in _CONV_LENGTHS_1D:
        signals = _hilbert_signals(n)
        for x in signals:
            for h in _CONV_KERNELS_1D:
                add((n,), x, (len(h),), h, 0)
        for x in (signals[1], signals[4], signals[5]):
            for mode in (1, 2):
                for h in _CONV_KERNELS_1D:
                    add((n,), x, (len(h),), h, mode)
    for rows, cols in _CONV_SHAPES_2D:
        x = _conv_decimals_2d(rows, cols)
        for hs, h in _CONV_KERNELS_2D:
            for mode in (0, 1, 2):
                add((rows, cols), x, hs, h, mode)
    return grid


_CONV_GRID_TEXT = (
    "1-D: signals of lengths 1, 3, 8, 17 and 33 (the hilbert grid's impulse, ramp, "
    "alternating, constant, whole numbers, decimals, and decimals times 2^996 and 2^-1000; "
    "signals that coincide at length 1 once) against the kernels [0.75], [0.5, 0.5], "
    "[0.1, -0.2, 0.1], [1, -3, 3, -1] and [0.31, -0.12, 0.85, -0.47, 0.06, 0.93, -0.28]: "
    "mode full for every signal, modes same and valid for the ramp, whole numbers and "
    "decimals. 2-D: decimals ((7919 j + 31 rows + cols) mod 211 - 105) / 100 in shapes 3 x 4, "
    "5 x 5, 6 x 8 and 2 x 9 against a 1 x 1, a 2 x 2 mean, the 3 x 3 Laplacian and decimal "
    "kernels of 2 x 3, 3 x 1 and 4 x 4, in all three modes. Mode codes 0 full, 1 same, "
    "2 valid; valid only where x is at least as large as h along every axis (the crate "
    "refuses the rest)"
)

_CONV_INPUTS = ("x_shape", "x", "h_shape", "h", "mode")

_DIRECT_SCALE_TEXT = (
    "sum_k |x[k] h[i - k]| over the terms of each element (exact, rounded once): a direct "
    "sum of these products in any order errs by at most (number of terms) 2^-53 times this, "
    "also where y_i is small or 0 (tested)"
)

_DIRECT_TOLERANCE_TEXT = (
    "Under rule C (|v - r| <= T max(|r|, s)): with the scale, SciPy's direct evaluation is "
    "within 2^-48 max(|r|, s) on the grid and on random 1-D and 2-D arrays up to 300 "
    "samples, also with a large offset (tested), so 1e-13, the tolerance used where the "
    "conditioning is about 1, leaves a margin of more than 25"
)

CONVOLVE = Spec(
    name="convolve",
    description=(
        "Convolution of real arrays, scipy.signal.convolve(x, h, mode) (1-D and 2-D; SciPy "
        "chooses a direct sum on this grid): y[i] = sum_k x[k] h[i - k] over index tuples; "
        "mode full keeps every overlap, same the centre with x's shape (start "
        "(len_full - len_x) // 2 per axis), valid the positions where h lies inside x. Inputs "
        "and output flattened row by row, with their shapes. Reference: the exact sums in "
        "rational arithmetic on the input doubles, rounded once"
    ),
    inputs=_CONV_INPUTS,
    outputs=("y",),
    scale_formulas=(("y", _DIRECT_SCALE_TEXT),),
    scale_fn=_convolve_scales,
    tolerance=1e-13,
    tolerance_reason=_DIRECT_TOLERANCE_TEXT,
    grid_description=_CONV_GRID_TEXT,
    grid=_conv_grid,
    mpmath_fn=_mp_convolve,
    scipy_name="scipy.signal.convolve",
    scipy_fn=_sc_convolve,
)

CORRELATE = Spec(
    name="correlate",
    description=(
        "Cross-correlation of real arrays, scipy.signal.correlate(x, h, mode) (1-D and 2-D): "
        "the convolution of x with h reversed along every axis, z[i] = sum_k x[k] h[k - i "
        "+ (len_h - 1)] in mode full, with the same modes as convolve. Inputs and output "
        "flattened row by row, with their shapes. Reference: the exact sums in rational "
        "arithmetic on the input doubles, rounded once"
    ),
    inputs=_CONV_INPUTS,
    outputs=("y",),
    scale_formulas=(("y", _DIRECT_SCALE_TEXT),),
    scale_fn=_correlate_scales,
    tolerance=1e-13,
    tolerance_reason=_DIRECT_TOLERANCE_TEXT,
    grid_description=_CONV_GRID_TEXT,
    grid=_conv_grid,
    mpmath_fn=_mp_correlate,
    scipy_name="scipy.signal.correlate",
    scipy_fn=_sc_correlate,
)

FFTCONVOLVE = Spec(
    name="fftconvolve",
    description=(
        "Convolution of real arrays by FFT, scipy.signal.fftconvolve(x, h, mode) (1-D and "
        "2-D): the same function as convolve, y[i] = sum_k x[k] h[i - k], with the same "
        "modes. Inputs and output flattened row by row, with their shapes. Reference: the "
        "exact sums in rational arithmetic on the input doubles, rounded once"
    ),
    inputs=_CONV_INPUTS,
    outputs=("y",),
    scale_formulas=(
        (
            "y",
            (
                "min(|x|_2 |h|_1, |x|_1 |h|_2) for every element: an FFT convolution mixes "
                "every product into every element, and its rounding error is a small "
                "multiple of 2^-53 times either norm product (Parseval: the spectrum of x has "
                "2-norm sqrt(N) |x|_2, the spectrum of h is at most |h|_1 in modulus), also "
                "where y_i is small or 0 (tested)"
            ),
        ),
    ),
    scale_fn=_fftconvolve_scales,
    tolerance=1e-13,
    tolerance_reason=(
        "Under rule C (|v - r| <= T max(|r|, s)): with the scale, SciPy's FFT evaluation is "
        "within 2^-48 max(|r|, s) on the grid and on random 1-D and 2-D arrays up to 300 "
        "samples, also with a large offset (tested), so 1e-13, the tolerance used where the "
        "conditioning is about 1, leaves a margin of more than 25"
    ),
    grid_description=_CONV_GRID_TEXT,
    grid=_conv_grid,
    mpmath_fn=_mp_convolve,
    scipy_name="scipy.signal.fftconvolve",
    scipy_fn=_sc_fftconvolve,
)


# Arrays: ranks and standard scores (roadmap step 4, part 103; rule C in
# docs/conventions.md). A rank is a count of comparisons between doubles, so ranks
# are exact, halves included. A sample with a NaN has no order, and a constant
# sample no standard scores (0 / 0): every element is undefined there, but the
# result still has one element per value, so NaN is recorded for each.

_RANK_METHODS = ("average", "min", "max", "ordinal")
_RANK_FINITE = (
    (3.0,),
    (1.0, 3.0, 2.0, 2.0),
    (2.0, 2.0, 2.0),
    (1.0, 2.0, 3.0, 4.0, 5.0),
    (5.0, 4.0, 3.0, 2.0, 1.0),
    (0.0, -0.0, 1.0, -1.0, -0.0),  # the two zeros are equal
    (1.0, 1.0 + 2.0**-52, 1.0, 1.0 - 2.0**-53),  # neighbouring doubles are not
    (0.1 + 0.2, 0.3, 0.3, 0.1 + 0.2),
    (5e-324, 0.0, -5e-324, 1e-323, 5e-324),
    (1.7976931348623157e308, -1.7976931348623157e308, 1e308, 1.7976931348623157e308),
    tuple(float((7919 * i) % 19 - 9) for i in range(30)),
    tuple(((104729 * i + 17) % 23 - 11) / 10 for i in range(100)),
)
_RANK_INFINITE = (
    (math.inf, 1.0, -math.inf),
    (math.inf, math.inf),
    (-math.inf, -math.inf, 0.0),
    (1.0, math.inf, 1.0, math.inf, math.inf),
    (math.inf, 1.0, math.inf, -math.inf, 2.0, -math.inf),  # finding 089's sample
)
_RANK_NAN = (
    (math.nan,),
    (1.0, math.nan, 0.5),
    (math.nan, math.nan, 1.0),
    (math.inf, math.nan, math.inf),
)


def _rankdata_grid() -> list[tuple[tuple[float, ...], float]]:
    samples = (*_RANK_FINITE, *_RANK_INFINITE, *_RANK_NAN)
    return [(x, float(m)) for x in samples for m in range(len(_RANK_METHODS))]


def _mp_rankdata(x: list, method) -> list[mpmath.mpf | int]:
    """Each value's rank by counting the values below it and equal to it: `below` + 1 is
    the smallest rank of its group of ties, `below` + `equal` the largest."""
    xs, kind = _floats(x), _RANK_METHODS[int(method)]
    ranks = []
    for i, v in enumerate(xs):
        below, equal = sum(w < v for w in xs), xs.count(v)
        earlier = xs[:i].count(v)
        ranks.append(
            {
                "average": mpmath.mpf(2 * below + equal + 1) / 2,
                "min": below + 1,
                "max": below + equal,
                "ordinal": below + earlier + 1,
            }[kind]
        )
    return ranks


RANKDATA = Spec(
    name="rankdata",
    description=(
        "Ranks of the values of a sample, 1 for the smallest (scipy.stats.rankdata(x, method)). "
        "Input method is a code for how equal values are ranked: 0 average (the mean of their "
        "places), 1 min (the first place), 2 max (the last), 3 ordinal (one place each, in the "
        "order of the sample). Two infinities of the same sign are equal, and so are 0 and -0. "
        "Output: one rank per value (exact)"
    ),
    inputs=("x", "method"),
    outputs=("ranks",),
    exact_outputs=("ranks",),
    tolerance=1e-13,
    tolerance_reason=(
        "Unused: the only output is exact (a rank is a count of exact comparisons, a whole "
        "number or a half)"
    ),
    grid_description=(
        "Every method on 12 finite samples (single, distinct, sorted either way, tied, all equal; "
        "0 and -0; neighbouring doubles; 0.1 + 0.2 beside 0.3; subnormal numbers; the largest "
        "doubles of both signs; ((7919 i) mod 19) - 9, i < 30; (((104729 i + 17) mod 23) - 11) / 10, "
        "i < 100), 5 with infinities (single or repeated) and 4 with NaN, which cannot be "
        "ordered: every rank is undefined (tagged pole; one NaN per value recorded). The empty "
        "sample is left out: an empty answer and an error are both sensible"
    ),
    grid=_rankdata_grid,
    mpmath_fn=_mp_rankdata,
    scipy_name="scipy.stats.rankdata",
    scipy_fn=lambda x, method: list(st.rankdata(x, method=_RANK_METHODS[int(method)])),
    input_tags=lambda x, _method: [POLE] if any(math.isnan(v) for v in x) else [],
    undefined_length=lambda x, _method: len(x),
)


# Standard scores. The sample is x repeated `repeats` times (as for gmean), which
# changes no score; the output is the scores of the first len(x) values.
_ZSCORE_N = (3, 5, 10, 30, 100)
_ZSCORE_BASE = (0.0, 1.0, 10.0)
_ZSCORE_SCALES = (
    *(1e-300, 1e-200, 1e-160, 1e-150, 1e-100, 1e-20, 1e-9, 1e-6),
    *(1e6, 1e100, 1e150, 1e160, 1e200, 1e300),
)
_ZSCORE_REPEATS = (100.0, 1e4, 1e5)
_ZSCORE_LONG = ((0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7), (0.0, 1.0, 10.0))
# Constant samples: 0 / 0 (0.1: its rounded mean differs from it).
_ZSCORE_CONSTANT = (
    ((5.0,) * 10, 1.0),
    ((0.1,) * 10, 1.0),
    ((0.1,) * 3, 1.0),
    ((-7.0,), 1.0),
    ((0.1,), 1e4),
    ((1e8 + 0.1,) * 6, 1.0),
)


def _zscore_samples(locs: tuple[float, ...]) -> list[tuple[tuple[float, ...], float]]:
    return [(_skew_sample(n, loc, s), 1.0) for n in _ZSCORE_N for loc in locs for s in _SKEW_G1_S]


def _zscore_grid() -> list[tuple[tuple[float, ...], float]]:
    points = _zscore_samples((0.0,))
    points += [(x, 1.0) for x in (_ZSCORE_BASE, (1.0, 2.0), (-2.0, -1.0, 0.0, 1.0, 2.0))]
    points += [(tuple(s * v for v in _ZSCORE_BASE), 1.0) for s in (5e-324, *_ZSCORE_SCALES)]
    points += [
        (tuple(s * v for v in _skew_sample(10, 0.0, 0.3)), 1.0)
        for s in (*_ZSCORE_SCALES, 2.0**1022)
    ]
    points += [(x, k) for x in _ZSCORE_LONG for k in _ZSCORE_REPEATS]
    return [*points, *_ZSCORE_CONSTANT]


def _zscore_offset_grid() -> list[tuple[tuple[float, ...], float]]:
    locs = (10.0, 1e4, 1e8)
    long = [tuple(loc + 0.37 * i for i in range(7)) for loc in locs]  # finding 106's sample
    return _zscore_samples(locs) + [(x, k) for x in long for k in _ZSCORE_REPEATS]


def _mp_zscore(x: list, _repeats) -> list[mpmath.mpf]:
    """z_i = d_i / sqrt(m2) with the deviations d_i from the mean and their mean
    square m2 in exact fractions (ddof = 0). Repeating the sample changes nothing."""
    m2, _, d = _skew_moments(x)
    sd = mpmath.sqrt(_mp_fraction(m2))
    return [_mp_fraction(v) / sd for v in d]


def _zscore_scales(x: tuple[float, ...], _repeats: float) -> dict[str, list[float]]:
    """Rule C's scale |z_i| + mean_k |z_k|."""
    z = [abs(v) for v in _mp_zscore(list(x), 1.0)]
    mean = mpmath.fsum(z) / len(z)
    return {"z": [float(v + mean) for v in z]}


def _sc_zscore(x: list[float], repeats: float) -> list[float]:
    return list(st.zscore(np.tile(x, int(repeats)))[: len(x)])


_ZSCORE_SCALE = (
    "z",
    (
        "|z_i| + mean_k |z_k|: the size of the value's deviation from the mean and of the mean of "
        "the deviations, in units of the standard deviation. The inputs are exact, so a sound "
        "evaluation subtracts a rounded mean, takes the mean of the deviations off as well (which "
        "removes the first mean's error), and divides by the root of their mean square; each step "
        "errs by a small multiple of 2^-53 times this (tested). How far the data lie from 0 is "
        "not in the scale, as for skew"
    ),
)
_ZSCORE_TOLERANCE = (
    "Under rule C (|v - r| <= T max(|r|, s)): with the scale, a plain double evaluation that "
    "scales the sample by a power of 2, subtracts the mean twice and adds with a compensated sum "
    "is within 2^-51 max(|r|, s) at every point of zscore and zscore_offset (tested), so 1e-13, the "
    "tolerance used where the conditioning is about 1, leaves a margin of more than 200. "
)

ZSCORE = Spec(
    name="zscore",
    description=(
        "Standard scores z_i = (x_i - mean) / sd with the population standard deviation "
        "(scipy.stats.zscore's default, ddof=0). The sample is x repeated `repeats` times, which "
        "changes no score. Output: the scores of the first len(x) values"
    ),
    inputs=("x", "repeats"),
    outputs=("z",),
    scale_formulas=(_ZSCORE_SCALE,),
    scale_fn=_zscore_scales,
    tolerance=1e-13,
    tolerance_reason=(
        _ZSCORE_TOLERANCE
        + "SciPy fails 14 points, every sample times 1e-160 or less (5e-324, 1e-300, "
        "1e-200, 1e-160) or 1e160 or more (1e160, 1e200, 1e300, 2^1022), where the squares underflow or overflow: "
        "NaN, all 0, or off by up to 1e-3; its worst error elsewhere is 2.4e-16. It gives "
        "NaN at the constant samples"
    ),
    grid_description=(
        "Not repeated: x_i = u_i + s u_i^2 with u_i = ((7919 i) mod 1000 - 500) / 1000, i = "
        "0..n-1, s in {-3, 0.3, 3}, and u_i with 50 added to the first value, for n in {3, 5, 10, "
        "30, 100}; (0, 1, 10); (1, 2); (-2, -1, 0, 1, 2); (0, 1, 10) and the n = 10, s = 0.3 sample "
        "times 1e-300, 1e-200, 1e-160, 1e-150, 1e-100, 1e-20, 1e-9, 1e-6, 1e6, 1e100, 1e150, 1e160, "
        "1e200, 1e300, the first also times 5e-324 and the second times 2^1022. Repeated 100, 1e4 "
        "and 1e5 times: (0.1, 0.2, .., 0.7) and (0, 1, 10). Constant samples, where every score is "
        "0 / 0 (tagged pole; one NaN per value recorded): 5 and 0.1 ten times, 0.1 three and 1e4 "
        "times, -7 once, 100000000.1 six times"
    ),
    grid=_zscore_grid,
    mpmath_fn=_mp_zscore,
    scipy_name="scipy.stats.zscore",
    scipy_fn=_sc_zscore,
    input_tags=lambda x, _repeats: _skew_tags(x),
    undefined_length=lambda x, _repeats: len(x),
)

ZSCORE_OFFSET = Spec(
    name="zscore_offset",
    description="Standard scores (as zscore) of samples far from 0 compared with their spread",
    inputs=("x", "repeats"),
    outputs=("z",),
    scale_formulas=(_ZSCORE_SCALE,),
    scale_fn=_zscore_scales,
    tolerance=1e-13,
    tolerance_reason=(
        _ZSCORE_TOLERANCE + "The distance from 0 costs nothing that double precision forces "
        "(owner, 2026-12-24: such data are judged strictly). A method that uses the rounded mean as "
        "it is shifts every score by up to about |mean| 2^-53 / sd. A dataset of its own, so that "
        "this loss is seen apart from zscore's results. SciPy is such a method and fails 34 points, by up to 8.9e-8 at loc = 1e8"
    ),
    grid_description=(
        "Not repeated: x_i = loc + u_i + s u_i^2 with u_i = ((7919 i) mod 1000 - 500) / 1000, i = "
        "0..n-1, s in {-3, 0.3, 3}, and loc + u_i with 50 added to the first value: n in {3, 5, 10, "
        "30, 100}, loc in {10, 1e4, 1e8}. Repeated 100, 1e4 and 1e5 times: loc + 0.37 i, i = 0..6, "
        "for the same loc"
    ),
    grid=_zscore_offset_grid,
    mpmath_fn=_mp_zscore,
    scipy_name="scipy.stats.zscore",
    scipy_fn=_sc_zscore,
)


# --- linear_sum_assignment, boxcox, gaussian_kde (roadmap step 4, part 109) ---------
#
# An assignment is a list of places, compared exactly. The optimum is found and proven in
# exact fractions, so no rounding takes part in any comparison.


def _assignment_entries(rows: int, columns: int, seed: int) -> tuple[float, ...]:
    """Uneven whole numbers below 2^31, so that two assignments hardly ever cost the same."""
    return tuple(
        float((48271 * i**3 + 1234567 * i * i + 987654321 * i * seed) % (2**31 - 1))
        for i in range(1, rows * columns + 1)
    )


# rows, columns, seed
_ASSIGNMENT_SHAPES = (
    *((1, 1, 1), (1, 4, 1), (4, 1, 1), (2, 2, 1), (3, 3, 1), (4, 4, 1), (5, 5, 1), (8, 8, 1)),
    *((10, 10, 1), (3, 7, 1), (7, 3, 1), (5, 12, 1), (12, 5, 1), (20, 20, 1), (30, 30, 1)),
)
_ASSIGNMENT_SCALES = (5e-324, 1e-300, 1e-160, 1e-20, 1e20, 1e160, 1e290, 8e298)
# A row (then a column) far from 0 whose two costs differ by one unit in their last place,
# beside costs of that size: the difference decides, and no subtraction rounds it.
_ASSIGNMENT_BESIDE = tuple(
    m
    for d, small in ((1e8, 1.2e-8), (1e15, 0.1))
    for m in ((0.0, small, d, d + math.ulp(d)), (0.0, d, small, d + math.ulp(d)))
)
_INF = math.inf
# Matrices with forbidden pairs (infinite cost): entries, columns.
_ASSIGNMENT_FORBIDDEN = (
    ((_INF, 2.0, 3.0, 4.0), 2),  # finding 104's
    ((1.0, _INF, _INF, _INF, 2.0, _INF, _INF, _INF, 3.0), 3),  # one way only
    ((4.0, 1.0, 3.0, 2.0, 0.0, _INF, 3.0, _INF, 2.0), 3),
    ((_INF, 1.5, 0.5, 7.0, 2.5, _INF, 9.0, 1.0, 3.0, 0.25, _INF, 4.0), 4),
    ((_INF, 1.5, 0.5, 7.0, 2.5, _INF, 9.0, 1.0, 3.0, 0.25, _INF, 4.0), 3),
)


def _assignment_with(
    entries: tuple[float, ...], places: tuple[int, ...], value: float
) -> tuple[float, ...]:
    return tuple(value if i in places else v for i, v in enumerate(entries))


def _assignment_small(entries: tuple[float, ...]) -> tuple[float, ...]:
    return tuple(v / 2**28 for v in entries)  # below 8


def _linear_sum_assignment_grid() -> list[tuple[tuple[float, ...], float, float]]:
    points = []
    for rows, columns, seed in _ASSIGNMENT_SHAPES:
        cost = _assignment_small(_assignment_entries(rows, columns, seed))
        points += [(cost, float(columns), m) for m in (0.0, 1.0)]
    five = _assignment_entries(5, 5, 1)
    eight = _assignment_small(_assignment_entries(8, 8, 1))
    mixed = tuple(v - 5 for v in eight)
    points += [(mixed, 8.0, m) for m in (0.0, 1.0)]
    points += [(tuple(s * v for v in five), 5.0, 0.0) for s in _ASSIGNMENT_SCALES]
    points += [(tuple(-8e298 * v for v in five), 5.0, 0.0)]
    # Costs far from 0: all of them, one row, one column, each row by its own amount.
    points += [(tuple(d + v for v in eight), 8.0, 0.0) for d in (1e4, 1e8, 1e12)]
    for d in (1e8, 1e12, 1e15):
        points += [
            (tuple(d * (i // 8 == 3) + v for i, v in enumerate(eight)), 8.0, 0.0),
            (tuple(d * (i % 8 == 3) + v for i, v in enumerate(eight)), 8.0, 0.0),
        ]
    points += [(tuple(10.0 ** (2 * (i // 8)) + v for i, v in enumerate(eight)), 8.0, 0.0)]
    points += [(cost, 2.0, 0.0) for cost in _ASSIGNMENT_BESIDE]
    # Forbidden pairs, given a large finite cost instead of an infinite one.
    away = tuple(range(0, 64, 3))
    points += [(_assignment_with(eight, away, d), 8.0, 0.0) for d in (1e4, 1e9, 1e15, 1e300)]
    # Forbidden pairs given as infinite costs.
    points += [
        (tuple(-v if m else v for v in cost), float(columns), m)
        for cost, columns in _ASSIGNMENT_FORBIDDEN
        for m in (0.0, 1.0)
    ]
    points += [(_assignment_with(eight, away, _INF), 8.0, 0.0)]
    # No assignment at all, or entries that are no costs.
    undefined = (
        ((_INF, _INF, 1.0, 2.0), 0.0),
        ((_INF, 1.0, _INF, 2.0), 0.0),
        ((math.nan, 1.0, 2.0, 3.0), 0.0),
        ((-_INF, 1.0, 2.0, 3.0), 0.0),
        ((_INF, 1.0, 2.0, 3.0), 1.0),
        ((-_INF, -_INF, 1.0, 2.0), 1.0),
    )
    return points + [(cost, 2.0, m) for cost, m in undefined]


def _assignment_costs(cost, columns, maximize) -> list[list[Fraction | None]] | None:
    """The matrix to minimise with at most as many rows as columns (transposed if it has
    more), exactly; None for a forbidden pair. None instead of a matrix if an entry is no cost."""
    k, sign = int(columns), -1 if maximize else 1
    values = [sign * v for v in _floats(cost)]
    if any(math.isnan(v) or v == -_INF for v in values):
        return None
    exact = [None if v == _INF else Fraction(v) for v in values]
    matrix = [exact[i : i + k] for i in range(0, len(exact), k)]
    return [list(c) for c in zip(*matrix, strict=True)] if len(matrix) > k else matrix


def _assignment_of(costs: list[list[Fraction | None]]) -> list[int] | None:
    """The column of each row in an assignment of the smallest total cost, or None if there is
    none: rows are added one by one along a shortest augmenting path (J. Edmonds, R. M. Karp,
    J. ACM 19, 1972; N. Tomizawa, Networks 1, 1971), found by Bellman and Ford's method, which
    needs no reduced costs."""
    columns = range(len(costs[0]))
    owner: dict[int, int] = {}
    for start in range(len(costs)):
        # distance[j]: the change of the total if a chain of moves that begins with the new
        # row ends at column j; before[j]: the column that the row now taking j gives up.
        distance: dict[int, Fraction] = {j: c for j, c in enumerate(costs[start]) if c is not None}
        before: dict[int, int | None] = dict.fromkeys(distance)
        changed = True
        while changed:
            changed = False
            for k, row in owner.items():
                if k not in distance:
                    continue
                for j in columns:
                    if costs[row][j] is None or j == k:
                        continue
                    d = distance[k] - costs[row][k] + costs[row][j]
                    if j not in distance or d < distance[j]:
                        distance[j], before[j], changed = d, k, True
        free = [j for j in columns if j in distance and j not in owner]
        if not free:
            return None
        j = min(free, key=lambda c: distance[c])
        while before[j] is not None:
            owner[j] = owner[before[j]]
            j = before[j]
        owner[j] = start
    return [k for _, k in sorted((row, k) for k, row in owner.items())]


def _assignment_pairs(cost, columns, maximize) -> tuple[list[int], list[int]] | None:
    """Rows, in increasing order, and their columns, or None if there is no assignment."""
    costs = _assignment_costs(cost, columns, maximize)
    chosen = None if costs is None else _assignment_of(costs)
    if chosen is None:
        return None
    if len(cost) > int(columns) ** 2:  # transposed: chosen are rows
        pairs = sorted((row, column) for column, row in enumerate(chosen))
        return [r for r, _ in pairs], [c for _, c in pairs]
    return list(range(len(chosen))), chosen


def _assignment_tags(cost: tuple, columns: float, maximize: float) -> list[str]:
    return [POLE] if _assignment_pairs(cost, columns, maximize) is None else []


def _sc_linear_sum_assignment(cost: list[float], columns: float, maximize: float):
    matrix = np.array(cost).reshape(-1, int(columns))
    return so.linear_sum_assignment(matrix, maximize=maximize != 0)


# Matrices with several optimal assignments: whole numbers and halves, so that every total is
# a double. Entries, columns, maximize.
def _assignment_cost_grid() -> list[tuple[tuple[float, ...], float, float]]:
    def small(rows: int, columns: int, below: int) -> tuple[float, ...]:
        return tuple(float(int(v) % below) for v in _assignment_entries(rows, columns, 2))

    points = [
        ((1.0,) * 16, 4.0, 0.0),
        ((0.0,) * 15, 5.0, 0.0),
        ((1.0, 2.0, 2.0, 3.0), 2.0, 0.0),
        ((0.0, 1.0, 1.0, 2.0), 2.0, 1.0),
        ((0.0, 0.0, 5.0, 0.0, 0.0, 5.0, 5.0, 0.0, 0.0), 3.0, 0.0),
    ]
    points += [
        (small(rows, columns, below), float(columns), m)
        for rows, columns, below in ((6, 6, 4), (8, 8, 3), (10, 10, 2), (4, 9, 3), (9, 4, 3))
        for m in (0.0, 1.0)
    ]
    six = small(6, 6, 4)
    points += [
        (tuple(v / 2 - 1 for v in six), 6.0, 0.0),
        (tuple(1e6 + v for v in six), 6.0, 0.0),
        (tuple(2.0**900 * v for v in six), 6.0, 0.0),
        (tuple(2.0**-1070 * v for v in six), 6.0, 0.0),
        (_assignment_with(six, tuple(range(0, 36, 5)), _INF), 6.0, 0.0),
        (_assignment_with(small(4, 9, 3), tuple(range(0, 36, 4)), -_INF), 9.0, 1.0),
    ]
    return points


def _mp_assignment_cost(cost, columns, maximize) -> mpmath.mpf:
    values, k = _floats(cost), int(columns)
    rows, chosen = _assignment_pairs(cost, columns, maximize)
    return _mp_fraction(sum(Fraction(values[r * k + c]) for r, c in zip(rows, chosen, strict=True)))


def _sc_assignment_cost(cost: list[float], columns: float, maximize: float) -> float:
    matrix = np.array(cost).reshape(-1, int(columns))
    return float(matrix[so.linear_sum_assignment(matrix, maximize=maximize != 0)].sum())


_ASSIGNMENT_INPUT_TEXT = (
    "Input cost is the matrix row by row, `columns` its number of columns; maximize = 1 looks for the largest total. An "
    "infinite cost (minus infinity when maximizing) forbids a pair. A matrix with more rows than columns leaves rows out, one with more columns leaves columns out"
)

LINEAR_SUM_ASSIGNMENT = Spec(
    name="linear_sum_assignment",
    description=(
        "The assignment of rows to columns, each used once at most, with the smallest total cost (scipy.optimize.linear_sum_assignment(cost, maximize)). "
        f"{_ASSIGNMENT_INPUT_TEXT}. Outputs: the rows used, in increasing order, and the column of each (exact)"
    ),
    inputs=("cost", "columns", "maximize"),
    outputs=("row_ind", "col_ind"),
    exact_outputs=("row_ind", "col_ind"),
    tolerance=1e-13,
    tolerance_reason=(
        "Unused: both outputs are exact. Every matrix has exactly one best assignment, and it is the best by more than rounding can hide: two assignments are "
        "compared by the differences of their costs row by row (or column by column if there are more rows), and every other assignment is worse by more than 1/2048 of the sum of those differences' sizes (tested). An "
        "amount added to a whole row or column is in none of the differences, so it allows nothing (owner, 2026-12-24, question 7)"
    ),
    grid_description=(
        "Costs c / 2^28 (below 8) with c = (48271 i^3 + 1234567 i^2 + 987654321 i) mod (2^31 - 1), i = 1, 2, .., for 1 x 1, 1 x 4, 4 x 1, 2 x 2, 3 x 3, 4 x 4, 5 x 5, 8 x 8, 10 x 10, 3 x 7, 7 x 3, 5 x 12, 12 x 5, 20 x 20 and 30 x 30 "
        "matrices, smallest and largest total; the 8 x 8 costs less 5; the 5 x 5 numbers c times 5e-324, 1e-300, 1e-160, 1e-20, 1e20, 1e160, 1e290, 8e298 and -8e298; the 8 x 8 costs with 1e4, 1e8 or 1e12 added to all, 1e8, 1e12 or 1e15 added to one row or "
        "one column, 10^(2 i) added to row i = 0, 1, .., and with every third entry replaced by 1e4, 1e9, 1e15, 1e300 or infinity (forbidden pairs). Five small matrices with infinite entries, each also negated and maximized. "
        "Four 2 x 2 matrices with 1e8 or 1e15 in one row or column, whose two costs there differ by one unit in the last place, about the size of the other costs. "
        "Undefined (tagged pole, no elements): no assignment without a forbidden pair, a NaN, a cost of minus infinity (infinity when maximizing)"
    ),
    grid=_linear_sum_assignment_grid,
    mpmath_fn=_assignment_pairs,
    scipy_name="scipy.optimize.linear_sum_assignment",
    scipy_fn=_sc_linear_sum_assignment,
    input_tags=_assignment_tags,
)

LINEAR_SUM_ASSIGNMENT_COST = Spec(
    name="linear_sum_assignment_cost",
    description=(
        "The total cost of the best assignment of rows to columns (cost[scipy.optimize.linear_sum_assignment(cost, maximize)].sum()), for matrices with "
        f"several best assignments, all equally right. {_ASSIGNMENT_INPUT_TEXT}. Output: the total cost of the pairs returned, which must be an assignment"
    ),
    inputs=("cost", "columns", "maximize"),
    tolerance=0.0,
    tolerance_reason=(
        "Every cost is a small whole number, half of one, or that times a power of 2, or 1e6 plus one, so every total is a double and is added without rounding: any best "
        "assignment gives exactly this number"
    ),
    grid_description=(
        "A constant 4 x 4 matrix, a 3 x 5 matrix of zeros, three matrices with a tie by hand; ((48271 i^3 + 1234567 i^2 + 1975308642 i) mod (2^31 - 1)) mod k, i = 1, 2, .., for 6 x 6 (k = 4), 8 x 8 (3), 10 x 10 (2), 4 x 9 (3) and "
        "9 x 4 (3) matrices, smallest and largest total; the 6 x 6 one halved less 1, plus 1e6, times 2^900 and 2^-1070, and with every fifth entry infinite; the 4 x 9 one with every fourth entry minus "
        "infinity, maximized"
    ),
    grid=_assignment_cost_grid,
    mpmath_fn=_mp_assignment_cost,
    scipy_name="scipy.optimize.linear_sum_assignment",
    scipy_fn=_sc_assignment_cost,
)


# The Box-Cox transformation at a given lambda. For lambda = 0 it is the logarithm.
_BOXCOX_LAMBDA = (
    *(5e-324, 1e-310, 1e-30, 1e-17, 1e-13, 1e-12, 1e-11, 5e-11, 9.99e-11, 1.0001e-10, 1e-9),
    *(1e-6, 1e-3, 0.1, 1 / 3, 0.5, 1.0),
)
_BOXCOX_Y = {
    "ordinary": (0.02, 0.5, 1.0, 1.7, 2.0, 12.5, 340.0, 1e4),
    "near 1": (
        *(1 - 1e-3, 1 - 1e-8, 1 - 1e-15, 1 - 2.0**-53),
        *(1 + 2.0**-52, 1 + 1e-15, 1 + 1e-8, 1 + 1e-3),
    ),
    "wide": (5e-324, 1e-300, 1e-100, 1e-10, 1e10, 1e100, 1e300, 1.7e308),
}
_BOXCOX_LARGER = (1.5, 2.0, 3.0, 5.0)  # y^lambda overflows for the wide values


def _boxcox_grid() -> list[tuple[tuple[float, ...], float]]:
    lambdas = [0.0] + [s * v for v in _BOXCOX_LAMBDA for s in (1.0, -1.0)]
    points = []
    for name, y in _BOXCOX_Y.items():
        # At lambda = -1 the smallest double's result is no double.
        points += [(y[1:] if name == "wide" and v == -1.0 else y, v) for v in lambdas]
        if name == "ordinary":
            points += [(y, s * v) for v in _BOXCOX_LARGER for s in (1.0, -1.0)]
    return [*points, ((1e200, 1e300), 2.0), ((1e-200, 1e-300), -2.0), ((-1.0, -2.5), 0.5)]


def _mp_boxcox(y: list[mpmath.mpf], lam: mpmath.mpf) -> list[mpmath.mpf]:
    """(y^lambda - 1) / lambda = expm1(lambda ln y) / lambda (Box and Cox 1964). mpmath's expm1
    keeps the digits of a small result; for a subnormal lambda the quotient is ln y."""
    logs = [mpmath.log(v) for v in y]
    return logs if lam == 0 else [mpmath.expm1(lam * v) / lam for v in logs]


BOXCOX = Spec(
    name="boxcox",
    description=(
        "Box-Cox transformation of positive data at a given lambda (scipy.stats.boxcox(y, lmbda)): (y_i^lambda - 1) / lambda, "
        "and ln y_i for lambda = 0. The lambda that scipy.stats.boxcox estimates when none is given is not in this dataset"
    ),
    inputs=("y", "lmbda"),
    outputs=("t",),
    scale_formulas=(
        (
            "t",
            "0: each value has one input and is judged by its own size (the scalar rule)",
        ),
    ),
    scale_fn=lambda y, _lam: {"t": [0.0] * len(y)},
    tolerance=1e-13,
    tolerance_reason=(
        "The inputs are exact. With L = lambda ln y a careful method takes expm1(L) / lambda for |L| < 1, which loses a few units of 2^-53, and pow(y, lambda) - 1 beyond, where "
        "pow is good to a unit and the subtraction loses at most a factor of 1.6: within 2^-50 everywhere on this grid (tested). 1e-13, the usual tolerance, leaves a margin of 100. "
        "exp(L) for large L costs up to |L| 2^-53 more, 7.9e-14 at the largest double. SciPy's worst error is 3.1e-14"
    ),
    grid_description=(
        "lambda = 0 and +-{5e-324, 1e-310, 1e-30, 1e-17, 1e-13, 1e-12, 1e-11, 5e-11, 9.99e-11, 1.0001e-10, 1e-9, 1e-6, 1e-3, 0.1, 1/3, 0.5, 1} for three sets of 8 values y: ordinary (0.02, 0.5, 1, 1.7, 2, 12.5, 340, 1e4), "
        "near 1 (1 -+ 1e-3, 1e-8, 1e-15 and the neighbouring doubles) and wide (5e-324, 1e-300, 1e-100, 1e-10, 1e10, 1e100, 1e300, 1.7e308; without 5e-324 at lambda = -1, where the result is no double); the ordinary ones also for "
        "lambda = +-{1.5, 2, 3, 5}. (1e200, 1e300) at lambda = 2 and (1e-200, 1e-300) at -2 are beyond the doubles (tagged overflow); (-1, -2.5) at 0.5 is undefined (tagged pole). Left out: y = 0, for which SciPy gives the limit -1 / lambda or -infinity and which the "
        "transformation, defined for positive data, does not cover"
    ),
    grid=_boxcox_grid,
    mpmath_fn=_mp_boxcox,
    scipy_name="scipy.stats.boxcox",
    scipy_fn=lambda y, lam: list(st.boxcox(np.array(y), lmbda=lam)),
    input_tags=lambda y, _lam: [POLE] if min(y) < 0 else [],
    undefined_length=lambda y, _lam: len(y),
)


# Gaussian kernel density estimates with the bandwidth given, as the crates take it:
# SciPy's factor is the bandwidth over the sample's standard deviation. The sample is x
# repeated `repeats` times, as for zscore.
def _density_sample(n: int) -> tuple[float, ...]:
    return tuple(3 * v for v in _skew_sample(n, 0.0, 0.3))


_DENSITY_EVEN = tuple(i / 2 for i in range(9))  # 0, 0.5, .., 4
_DENSITY_SCALES = (2.0**-1000, 1e-160, 1e-9, 1e9, 1e160, 2.0**1000)
_DENSITY_OFFSETS = (1e4, 1e8, 1e12)
_DENSITY_REPEATS = (100.0, 1e4)
_DENSITY_LONG = ((0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7), (0.0, 1.0, 10.0))


def _density_queries(x: tuple[float, ...], h: float) -> tuple[float, ...]:
    """A value of the sample, a place between two, and the ends of the sample and beyond."""
    low, high = min(x), max(x)
    return (x[len(x) // 2], (x[0] + x[1]) / 2, high, low - h, high + 3 * h, high + 10 * h)


def _density_scaled(x: tuple[float, ...], h: float, s: float) -> tuple:
    return (tuple(s * v for v in x), 1.0, s * h, tuple(s * v for v in _density_queries(x, h)))


def _gaussian_kde_grid() -> list[tuple[tuple[float, ...], float, float, tuple[float, ...]]]:
    points = []
    for n in (2, 5, 10, 30, 100):
        x = _density_sample(n)
        points += [(x, 1.0, h, _density_queries(x, h)) for h in (0.05 if n > 5 else 0.5, 0.3, 2.0)]
    # At every one of these places a sample value lies at distance h.
    for h in (0.5, 1.0, 2.0):
        places = tuple(i / 2 for i in range(int(-2 * h), int(9 + 2 * h)))
        points.append((_DENSITY_EVEN, 1.0, h, places))
    ten = _density_sample(10)
    points += [_density_scaled(ten, 0.3, s) for s in _DENSITY_SCALES]
    points += [
        (x, k, h, _density_queries(x, h))
        for x, h in zip(_DENSITY_LONG, (0.1, 1.0), strict=True)
        for k in _DENSITY_REPEATS
    ]
    # No bandwidth: 0, as every rule of thumb gives for a constant sample.
    return [*points, ((5.0,) * 6, 1.0, 0.0, (4.0, 5.0)), (ten, 1.0, 0.0, (0.0, 0.5))]


def _gaussian_kde_offset_grid() -> list[tuple[tuple[float, ...], float, float, tuple[float, ...]]]:
    points = []
    for n in (5, 10, 30):
        for d in _DENSITY_OFFSETS:
            x = tuple(d + v for v in _density_sample(n))
            points += [(x, 1.0, h, _density_queries(x, h)) for h in (0.3, 2.0)]
    return points


def _density_exponents(x, h, xq) -> list[list[Fraction]]:
    """Per place the exponents ((xq - x_i) / h)^2 / 2, exactly."""
    xs, h = [Fraction(v) for v in _floats(x)], Fraction(float(h))
    return [[((Fraction(q) - v) / h) ** 2 / 2 for v in xs] for q in _floats(xq)]


def _density_sum(exponents: list[Fraction], norm: mpmath.mpf) -> mpmath.mpf:
    # A sum of positive terms; repeating the sample repeats the terms and n alike.
    with mpmath.extraprec(60):
        total = mpmath.fsum(mpmath.exp(-_mp_fraction(e)) for e in exponents)
        return total / (len(exponents) * norm)


def _mp_gaussian_kde(x, _repeats, h, xq) -> list[mpmath.mpf]:
    """(1 / (n h sqrt(2 pi))) sum_i exp(-((xq - x_i) / h)^2 / 2) (Parzen 1962)."""
    norm = h * mpmath.sqrt(2 * mpmath.pi)
    return [_density_sum(e, norm) for e in _density_exponents(x, h, xq)]


def _density_rounding_bound(exponents: list[Fraction]) -> float:
    terms = [mpmath.exp(-_mp_fraction(e)) for e in exponents]
    mean = mpmath.fsum(_mp_fraction(e) * t for e, t in zip(exponents, terms, strict=True))
    return float(5 * mean / mpmath.fsum(terms) + 8) * 2.0**-53


def gaussian_kde_rounding_bound(x: tuple, _repeats: float, h: float, xq: tuple) -> float:
    """What a careful method may lose at the worst of the places, in units of the value: with e_i the
    exponents, (5 mean(e_i) + 8) 2^-53, the mean weighted by the terms exp(-e_i): the difference, the
    quotient (both squared) and the square cost 5 units of e_i, and the exponential, the
    compensated sum and the factor in front 8 of the result."""
    return max(_density_rounding_bound(e) for e in _density_exponents(x, h, xq))


def _sc_gaussian_kde(x: list[float], repeats: float, h: float, xq: list[float]) -> list[float]:
    if h == 0:
        return [math.nan] * len(xq)  # SciPy raises LinAlgError
    sample = np.tile(x, int(repeats))
    try:
        return list(st.gaussian_kde(sample, bw_method=h / np.std(sample, ddof=1))(xq))
    except ValueError:  # the variance is 0 or not a double (LinAlgError is one, too)
        return [math.nan] * len(xq)


_DENSITY_SCALE = (
    "y",
    "0: a sum of positive terms, in which nothing cancels, so each value is judged by its own size (the scalar rule)",
)
_DENSITY_TOLERANCE = (
    "Differences of doubles cost one rounding however far the data lie from 0. A careful method (compensated or pairwise sum) loses (5 e + 8) 2^-53 with e the exponent "
    "((xq - x_i) / h)^2 / 2, averaged over the terms: at most {bound} on this grid (tested, also with a plain double evaluation). 1e-13, the usual tolerance, is above it. "
)
_DENSITY_TEXT = (
    "Gaussian kernel density estimate, (1 / (n h sqrt(2 pi))) sum_i exp(-((xq - x_i) / h)^2 / 2), at the places xq "
    "(scipy.stats.gaussian_kde(x, bw_method=h / std(x, ddof=1))(xq): SciPy takes the bandwidth h as a multiple of the sample's standard deviation). The sample is x repeated `repeats` times"
)
_DENSITY_SAMPLE_TEXT = "x_i = 3 (u_i + 0.3 u_i^2), u_i = ((7919 i) mod 1000 - 500) / 1000"
_DENSITY_PLACES_TEXT = "a sample value, the middle of the first two, the largest value, h below the smallest, 3 h and 10 h above the largest"

GAUSSIAN_KDE = Spec(
    name="gaussian_kde",
    description=_DENSITY_TEXT,
    inputs=("x", "repeats", "h", "xq"),
    scale_formulas=(_DENSITY_SCALE,),
    scale_fn=lambda _x, _repeats, _h, xq: {"y": [0.0] * len(xq)},
    tolerance=1e-13,
    tolerance_reason=_DENSITY_TOLERANCE.format(bound="3e-14")
    + "SciPy fails 6 points: times 2^-1000, 1e-160, 1e160 and 2^1000, where the variance it works out is no double, and the samples repeated 1e4 times (a plain sum, 7.2e-13 off); its worst error elsewhere is 3.7e-14",
    grid_description=(
        f"{_DENSITY_SAMPLE_TEXT}, n = 2, 5 (h = 0.3, 0.5, 2), 10, 30 and 100 (h = 0.05, 0.3, 2); 0, 0.5, .., 4 with h = 0.5, 1, 2 at every half from h below to h above; the n = 10 sample with h = 0.3, all times 2^-1000, 1e-160, 1e-9, 1e9, 1e160 and "
        "2^1000; (0.1, 0.2, .., 0.7) with h = 0.1 and (0, 1, 10) with h = 1, repeated 100 and 1e4 times; h = 0 for a constant sample and the n = 10 one (tagged pole: undefined, one NaN per place recorded). "
        f"Places unless said otherwise: {_DENSITY_PLACES_TEXT}"
    ),
    grid=_gaussian_kde_grid,
    mpmath_fn=_mp_gaussian_kde,
    scipy_name="scipy.stats.gaussian_kde",
    scipy_fn=_sc_gaussian_kde,
    input_tags=lambda _x, _repeats, h, _xq: [POLE] if h == 0 else [],
    undefined_length=lambda _x, _repeats, _h, xq: len(xq),
)

GAUSSIAN_KDE_OFFSET = Spec(
    name="gaussian_kde_offset",
    description=f"{_DENSITY_TEXT}. Data far from 0 compared with the bandwidth",
    inputs=("x", "repeats", "h", "xq"),
    scale_formulas=(_DENSITY_SCALE,),
    scale_fn=lambda _x, _repeats, _h, xq: {"y": [0.0] * len(xq)},
    tolerance=1e-13,
    tolerance_reason=_DENSITY_TOLERANCE.format(bound="3e-14")
    + "SciPy fails 10 of the 18 points, by up to 1.2e-3 at d = 1e12: it divides the data and the places by the bandwidth before it subtracts them; its worst error elsewhere is 5.9e-16",
    grid_description=(
        f"d + {_DENSITY_SAMPLE_TEXT[6:]}, n = 5, 10, 30, d = 1e4, 1e8, 1e12, h = 0.3, 2. Places: {_DENSITY_PLACES_TEXT}"
    ),
    grid=_gaussian_kde_offset_grid,
    mpmath_fn=_mp_gaussian_kde,
    scipy_name="scipy.stats.gaussian_kde",
    scipy_fn=_sc_gaussian_kde,
)


# Two dimensions, with uncorrelated coordinates: SciPy's kernel then has the axes of the
# coordinates, as the crates' always has. A sample that contains (-a, b), (a, -b) and
# (-a, -b) with every (a, b) is exactly uncorrelated.
_DENSITY_QUARTER = ((0.5, 1.0), (1.5, 0.25), (2.25, 1.75), (0.125, 3.0))
_DENSITY_LATTICE = tuple((float(a), float(b)) for a in range(-2, 3) for b in range(-2, 3))


def _density_mirrored(points: tuple) -> tuple[tuple[float, float], ...]:
    return tuple((s * a, t * b) for a, b in points for s in (1, -1) for t in (1, -1))


def _gaussian_kde_2d_grid() -> list[tuple]:
    def point(sample, hx, hy, places, d=(0.0, 0.0), s=1.0):
        x, y = (tuple(s * (d[k] + v[k]) for v in sample) for k in (0, 1))
        xq, yq = (tuple(s * (d[k] + v[k]) for v in places) for k in (0, 1))
        return (x, y, s * hx, s * hy, xq, yq)

    # With its quarter turn, the cloud has the same variance in both directions.
    quarter = _density_mirrored(_DENSITY_QUARTER)
    cloud = (*quarter, *((-b, a) for a, b in quarter))
    flat = tuple((a, b / 4) for a, b in cloud)
    places = ((0.0, 0.0), (0.5, 1.0), (1.0, -0.75), (3.0, 3.0), (-4.0, 3.0))
    points = [point(cloud, h, h, places) for h in (0.4, 0.5, 1.0, 3.0)]
    # At the inner points of a lattice others lie at the distance h = 1.
    inner = ((0.0, 0.0), (1.0, 0.0), (-1.0, 1.0), (2.0, 1.0), (1.0, 3.0))
    points += [point(_DENSITY_LATTICE, h, h, inner) for h in (1.0, 2.0)]
    points += [point(flat, h, h / 4, tuple((a, b / 4) for a, b in places)) for h in (0.5, 1.0)]
    points += [point(cloud, 0.5, 0.5, places, s=s) for s in (2.0**-500, 2.0**500)]
    points += [point(cloud, 0.5, 0.5, places, d=(d, -d)) for d in (1e4, 2.0**27, 2.0**40)]
    return points


def _mp_gaussian_kde_2d(x, y, hx, hy, xq, yq) -> list[mpmath.mpf]:
    """(1 / (2 pi n hx hy)) sum_i exp(-((xq - x_i) / hx)^2 / 2 - ((yq - y_i) / hy)^2 / 2)."""
    norm = 2 * mpmath.pi * hx * hy
    return [_density_sum(e, norm) for e in _density_exponents_2d(x, y, hx, hy, xq, yq)]


def _density_exponents_2d(x, y, hx, hy, xq, yq) -> list[list[Fraction]]:
    pairs = zip(_density_exponents(x, hx, xq), _density_exponents(y, hy, yq), strict=True)
    return [[a + b for a, b in zip(p, q, strict=True)] for p, q in pairs]


def gaussian_kde_2d_rounding_bound(*args) -> float:
    """As gaussian_kde_rounding_bound; the sum of the two exponents costs one unit more."""
    return max(_density_rounding_bound(e) * 1.2 for e in _density_exponents_2d(*args))


def _sc_gaussian_kde_2d(x, y, hx, hy, xq, yq) -> list[float]:
    try:
        return list(st.gaussian_kde([x, y], bw_method=hx / np.std(x, ddof=1))([xq, yq]))
    except ValueError:
        return [math.nan] * len(xq)


GAUSSIAN_KDE_2D = Spec(
    name="gaussian_kde_2d",
    description=(
        "Gaussian kernel density estimate in two dimensions for a sample with uncorrelated coordinates, (1 / (2 pi n hx hy)) sum_i exp(-((xq - x_i) / hx)^2 / 2 - ((yq - y_i) / hy)^2 / 2) "
        "(scipy.stats.gaussian_kde([x, y], bw_method=f)([xq, yq]), where hx = f std(x) and hy = f std(y); for correlated data SciPy also turns the kernel, which no crate does)"
    ),
    inputs=("x", "y", "hx", "hy", "xq", "yq"),
    outputs=("density",),
    scale_formulas=(("density", _DENSITY_SCALE[1]),),
    scale_fn=lambda _x, _y, _hx, _hy, xq, _yq: {"density": [0.0] * len(xq)},
    tolerance=1e-13,
    tolerance_reason=_DENSITY_TOLERANCE.format(bound="1.2e-14") + "SciPy's worst error is 1.7e-15",
    grid_description=(
        "Clouds with (-a, b), (a, -b) and (-a, -b) beside every (a, b), which makes the coordinates uncorrelated: 32 points from (0.5, 1), (1.5, 0.25), (2.25, 1.75) and (0.125, 3) with their quarter turns, "
        "hx = hy = 0.4, 0.5, 1, 3; the lattice of 5 x 5 whole numbers, hx = hy = 1, 2; the 32 points with y and hy divided by 4, hx = 0.5, 1; the 32 points with h = 0.5, all times 2^-500 and 2^500, "
        "and moved by (d, -d), d = 1e4, 2^27, 2^40. Five places each"
    ),
    grid=_gaussian_kde_2d_grid,
    mpmath_fn=_mp_gaussian_kde_2d,
    scipy_name="scipy.stats.gaussian_kde",
    scipy_fn=_sc_gaussian_kde_2d,
)


# Integrals of a function of one or two variables (roadmap step 4, part 104). The
# integrand is an input: a code for its formula and its two parameters p and q, so a
# crate's check evaluates the same formula (crates/integrands). The exact value is the
# integral's closed form at the double inputs.

# What every call is asked for, absolute and relative (SciPy's epsabs and epsrel).
_QUAD_REQUEST = 1e-10
_QUAD_LIMIT = 1000  # SciPy's `limit`: subintervals, 50 by default

_INTEGRANDS_1D = ("power", "log", "exp", "wave", "lorentz", "gauss", "kink", "step", "circle")
_INTEGRANDS_2D = ("power", "exp", "wave", "gauss", "point", "kink", "inverse")


def _integrand_1d(kind: float, p: float, q: float, x: float) -> float:
    """The integrands of quad and quad_inf in double precision."""
    match _INTEGRANDS_1D[int(kind)]:
        case "power":
            return x**p
        case "log":
            return math.log(x)
        case "exp":
            return math.exp(p * x)
        case "wave":
            return 1.0 + math.cos(p * x)
        case "lorentz":
            return p / (p * p + (x - q) * (x - q))
        case "gauss":
            return math.exp(-(((x - q) / p) ** 2)) / p
        case "kink":
            return abs(x - q)
        case "step":
            return 1.0 if x >= q else 0.0
        case _:
            return math.sqrt(1.0 - x * x)


def _integrand_2d(kind: float, p: float, q: float, x: float, y: float) -> float:
    """The integrands of dblquad in double precision."""
    match _INTEGRANDS_2D[int(kind)]:
        case "power":
            return x**p * y**q
        case "exp":
            return math.exp(p * x * y)
        case "wave":
            return 1.0 + math.cos(p * x + q * y)
        case "gauss":
            return math.exp(-((x - q) * (x - q) + (y - q) * (y - q)) / (p * p)) / (p * p)
        case "point":
            return p / (p * p + x * x + y * y) ** 1.5
        case "kink":
            return abs(x - y)
        case _:
            return 1.0 / (p + x + y)


def _codes(kinds: tuple[str, ...], rows: tuple) -> list[tuple[float, ...]]:
    """Grid points from (kind, parameters, ranges): every parameter set on every range."""
    return [
        (float(kinds.index(kind)), *params, *limits)
        for kind, parameters, ranges in rows
        for params in parameters
        for limits in ranges
    ]


_UNIT = (0.0, 1.0)
_QUAD_ROWS = (
    ("power", tuple((n, 0.0) for n in (0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 8.0)), (_UNIT,)),
    ("power", tuple((e, 0.0) for e in (0.25, 0.5, 1.5)), (_UNIT,)),
    ("power", tuple((e, 0.0) for e in (-0.1, -0.25, -0.5, -0.75, -0.9)), (_UNIT,)),
    ("power", ((-1.0, 0.0),), ((1.0, 2.0), (1.0, 100.0), (1e-4, 1.0))),
    ("power", ((-2.0, 0.0),), ((1.0, 2.0), (1.0, 100.0), (1.0, 1e4))),
    ("log", ((0.0, 0.0),), (_UNIT, (1.0, 5.0))),
    ("exp", tuple((r, 0.0) for r in (-8.0, -1.0, 1.0, 3.0)), (_UNIT,)),
    ("exp", ((-1.0, 0.0),), ((0.0, 10.0), (0.0, 100.0), (0.0, 1000.0))),
    (
        "wave",
        tuple((w, 0.0) for w in (1.0, 5.0, 10.0, 20.0, 30.0, 50.0, 100.0, 200.0, 300.0)),
        (_UNIT,),
    ),
    # Whole numbers of periods, which equally spaced samples can take for a constant.
    (
        "wave",
        tuple((2 * math.pi * n, 0.0) for n in (1, 2, 3, 4, 5, 8, 10, 16, 20, 32, 50)),
        (_UNIT,),
    ),
    ("wave", ((1.0, 0.0), (10.0, 0.0)), ((0.0, 10.0),)),
    (
        "lorentz",
        tuple((s, 0.0) for s in (1.0, 0.3, 0.1, 0.03, 0.01, 1e-3, 1e-4, 1e-6)),
        ((-1.0, 1.0),),
    ),
    ("lorentz", tuple((s, 0.3) for s in (0.3, 0.1, 0.03, 0.01, 1e-3, 1e-4)), (_UNIT,)),
    ("lorentz", ((1.0, 0.0),), ((0.0, 5.0), (0.0, 10.0), (0.0, 100.0), (0.0, 1000.0))),
    ("gauss", tuple((s, 0.5) for s in (1.0, 0.3, 0.1, 0.03)), (_UNIT,)),
    ("gauss", tuple((s, 0.3) for s in (0.3, 0.1, 0.03)), (_UNIT,)),
    ("gauss", ((1.0, 0.0),), ((-1.0, 1.0), (-5.0, 5.0), (-10.0, 10.0), (-20.0, 20.0))),
    ("gauss", ((1e-5, 0.0),), ((-5e-5, 5e-5),)),
    ("gauss", ((1e5, 0.0),), ((-5e5, 5e5),)),
    ("kink", tuple((0.0, c) for c in (0.5, 0.3, 1 / 3)), (_UNIT,)),
    ("kink", ((0.0, 0.0),), ((-1.0, 1.0), (-1.0, 2.0))),
    ("step", tuple((0.0, c) for c in (0.5, 0.3, 1 / 3)), (_UNIT,)),
    ("circle", ((0.0, 0.0),), ((-1.0, 1.0), _UNIT)),
    # Limits the other way round: the integral's sign changes.
    ("power", ((2.0, 0.0),), ((1.0, 0.0),)),
    ("exp", ((-1.0, 0.0),), ((1.0, 0.0),)),
    ("gauss", ((0.1, 0.5),), ((1.0, 0.0),)),
    ("wave", ((10.0, 0.0),), ((1.0, 0.0),)),
)  # fmt: skip

_REAL_LINE = (-math.inf, math.inf)
_QUAD_INF_ROWS = (
    ("exp", ((-1.0, 0.0), (-0.1, 0.0), (-5.0, 0.0)), ((0.0, math.inf),)),
    ("exp", ((1.0, 0.0),), ((-math.inf, 0.0), (-math.inf, 1.0))),
    ("power", ((-1.5, 0.0), (-2.0, 0.0), (-4.0, 0.0)), ((1.0, math.inf),)),
    ("lorentz", ((0.1, 0.0), (1.0, 0.0), (10.0, 0.0), (1.0, 3.0)), (_REAL_LINE,)),
    ("lorentz", ((0.1, 0.0), (1.0, 0.0), (10.0, 0.0)), ((0.0, math.inf),)),
    ("gauss", ((0.1, 0.0), (1.0, 0.0), (10.0, 0.0), (1.0, 3.0), (1.0, 10.0)), (_REAL_LINE,)),
    ("gauss", ((1.0, 0.0), (1.0, 3.0)), ((0.0, math.inf),)),
    ("gauss", ((1.0, 0.0), (1.0, 3.0)), ((-math.inf, 3.0),)),
)  # fmt: skip

_SQUARE = (0.0, 1.0, 0.0, 1.0)
_DBLQUAD_ROWS = (
    ("power", ((0.0, 0.0), (1.0, 1.0), (2.0, 1.0)), (_SQUARE, (0.0, 2.0, -1.0, 2.0))),
    ("power", ((3.0, 0.0), (0.5, 0.5), (1.5, 1.0), (-0.5, 0.0), (-0.5, -0.5)), (_SQUARE,)),
    ("exp", ((-1.0, 0.0), (1.0, 0.0), (3.0, 0.0)), (_SQUARE,)),
    ("exp", ((-1.0, 0.0),), ((0.0, 5.0, 0.0, 5.0),)),
    (
        "wave",
        ((1.0, 1.0), (3.0, 3.0), (5.0, 5.0), (8.0, 8.0), (20.0, 10.0), (50.0, 50.0)),
        (_SQUARE,),
    ),
    ("wave", ((1.0, 1.0),), ((0.0, 3.0, 0.0, 2.0), (-1.0, 1.0, -1.0, 1.0))),
    ("gauss", ((1.0, 0.5), (0.5, 0.5), (0.3, 0.5), (0.1, 0.5), (0.3, 0.3)), (_SQUARE,)),
    ("gauss", ((1.0, 0.0),), ((-1.0, 1.0, -1.0, 1.0), (-5.0, 5.0, -5.0, 5.0))),
    ("point", ((3.0, 0.0), (1.0, 0.0), (0.3, 0.0), (0.1, 0.0)), ((-1.0, 1.0, -1.0, 1.0),)),
    ("point", ((1.0, 0.0), (0.1, 0.0)), (_SQUARE,)),
    ("kink", ((0.0, 0.0),), (_SQUARE, (0.0, 1.0, 0.0, 2.0))),
    ("inverse", ((1.0, 0.0), (0.1, 0.0)), (_SQUARE,)),
)  # fmt: skip


def _mp_antiderivative(kind: float, p, q, x):
    """An antiderivative of the one-variable integrand, in closed form."""
    match _INTEGRANDS_1D[int(kind)]:
        case "power":
            if p == -1:
                return mpmath.log(x)
            if mpmath.isinf(x):
                return mpmath.mpf(0)  # p < -1 on every infinite range of the grid
            return x ** (p + 1) / (p + 1)
        case "log":
            return x * mpmath.log(x) - x if x else mpmath.mpf(0)
        case "exp":
            return mpmath.exp(p * x) / p
        case "wave":
            return x + mpmath.sin(p * x) / p
        case "lorentz":
            return mpmath.atan((x - q) / p)
        case "gauss":
            return mpmath.sqrt(mpmath.pi) / 2 * mpmath.erf((x - q) / p)
        case "kink":
            return (x - q) * abs(x - q) / 2
        case "step":
            return max(x, q)
        case _:
            return (x * mpmath.sqrt(1 - x * x) + mpmath.asin(x)) / 2


def _mp_quad(kind, p, q, a, b) -> mpmath.mpf:
    return _mp_antiderivative(kind, p, q, b) - _mp_antiderivative(kind, p, q, a)


def _mp_mixed_antiderivative(kind: float, p, q, x, y):
    """F with d^2 F / dx dy = the two-variable integrand, in closed form. "exp" uses the
    series of (Ei(t) - log |t| - gamma) / p at t = p x y (DLMF 6.6.2)."""
    match _INTEGRANDS_2D[int(kind)]:
        case "power":
            return x ** (p + 1) / (p + 1) * y ** (q + 1) / (q + 1)
        case "exp":
            t = p * x * y
            return (mpmath.ei(t) - mpmath.log(abs(t)) - mpmath.euler) / p if t else mpmath.mpf(0)
        case "wave":
            return x * y - mpmath.cos(p * x + q * y) / (p * q)
        case "gauss":
            return mpmath.pi / 4 * mpmath.erf((x - q) / p) * mpmath.erf((y - q) / p)
        case "point":
            return mpmath.atan(x * y / (p * mpmath.sqrt(p * p + x * x + y * y)))
        case "kink":
            return -(abs(x - y) ** 3) / 6
        case _:
            s = p + x + y
            return s * mpmath.log(s)


def _mp_dblquad(kind, p, q, a, b, c, d) -> mpmath.mpf:
    def f(x, y):
        return _mp_mixed_antiderivative(kind, p, q, x, y)

    return f(b, d) - f(a, d) - f(b, c) + f(a, c)


def _sc_quad(kind: float, p: float, q: float, a: float, b: float) -> float:
    return si.quad(
        lambda x: _integrand_1d(kind, p, q, x),
        a,
        b,
        epsabs=_QUAD_REQUEST,
        epsrel=_QUAD_REQUEST,
        limit=_QUAD_LIMIT,
    )[0]


def _sc_dblquad(kind, p, q, a, b, c, d) -> float:
    # SciPy's integrand takes the inner variable (y) first.
    return si.dblquad(
        lambda y, x: _integrand_2d(kind, p, q, x, y),
        a,
        b,
        c,
        d,
        epsabs=_QUAD_REQUEST,
        epsrel=_QUAD_REQUEST,
    )[0]


_QUAD_TOLERANCE_TEXT = (
    "Every call asks for an accuracy of 1e-10, absolute and, where the function takes one, "
    "relative, and any number that close to the integral is a right answer. Every integral here is "
    "at least 0.1 in size (tested), so an answer that meets the request is within 1e-9 of it "
    "relatively, and 1e-9 accepts nothing worse. Rounding costs far less: a plain Gauss-Legendre "
    "sum in double precision with panels that narrow towards the difficult places is within 1e-12 "
    "(tested). Judged is the value only, not an error estimate that comes with it. "
)
_QUAD_KINDS_TEXT = (
    "Input kind is a code for the integrand f, with parameters p and q: 0 x^p; 1 ln x; 2 e^(p x); "
    "3 1 + cos(p x); 4 p / (p^2 + (x - q)^2); 5 exp(-((x - q) / p)^2) / p; 6 |x - q|; 7 the step "
    "that is 1 for x >= q and 0 below; 8 sqrt(1 - x^2). Reference: the closed form at the double "
    "inputs"
)

QUAD = Spec(
    name="quad",
    description=(
        "Integral of a function f(x) from a to b (scipy.integrate.quad) at a requested accuracy "
        f"of 1e-10. {_QUAD_KINDS_TEXT}"
    ),
    inputs=("kind", "p", "q", "a", "b"),
    tolerance=1e-9,
    tolerance_reason=(
        _QUAD_TOLERANCE_TEXT
        + "SciPy (limit=1000) fails 1 point, the peak of width 1e-6 on [-1, 1], where its "
        "extrapolation gives -2e-6 instead of 3.14; its worst error elsewhere is 2.1e-14"
    ),
    grid_description=(
        "Powers x^p on [0, 1] for p = 0, 1, 2, 3, 4, 5, 8, 0.25, 0.5, 1.5 and, infinite at 0, "
        "-0.1, -0.25, -0.5, -0.75, -0.9; 1 / x and x^-2 on ranges up to [1, 1e4] and [1e-4, 1]; ln x "
        "on [0, 1] and [1, 5]; e^(p x), p from -8 to 3, on [0, 1] and e^-x up to 1000; 1 + cos(p x) on [0, 1] "
        "for 9 values of p from 1 to 300 and for whole numbers of periods (p = 2 pi n, n = 1, 2, 3, "
        "4, 5, 8, 10, 16, 20, 32, 50), and on [0, 10]; peaks p / (p^2 + (x - q)^2) of width 1 down to "
        "1e-4 (centred also 1e-6) at 0 on [-1, 1] and at 0.3 on [0, 1], and of width 1 on [0, 5] to [0, 1000]; bell "
        "curves of width 1 down to 0.03, on [-20, 20], and of width 1e-5 and 1e5; |x - q| and steps "
        "at 0.5, 0.3 and 1/3; sqrt(1 - x^2); four integrals with the limits exchanged. Left out: an "
        "empty range (0 and an error are both sensible) and peaks so narrow that no sample need "
        "meet them"
    ),
    grid=lambda: _codes(_INTEGRANDS_1D, _QUAD_ROWS),
    mpmath_fn=_mp_quad,
    scipy_name="scipy.integrate.quad",
    scipy_fn=_sc_quad,
)

QUAD_INF = Spec(
    name="quad_inf",
    description=(
        "Integral of a function f(x) over an infinite range (scipy.integrate.quad) at a requested "
        f"accuracy of 1e-10. {_QUAD_KINDS_TEXT}"
    ),
    inputs=("kind", "p", "q", "a", "b"),
    tolerance=1e-9,
    tolerance_reason=(
        _QUAD_TOLERANCE_TEXT
        + "A dataset of its own because some crates take finite ranges only. SciPy passes every point"
    ),
    grid_description=(
        "e^(p x) on [0, inf) for p = -0.1, -1, -5 and e^x on (-inf, 0] and (-inf, 1]; x^p on [1, inf) for p "
        "= -1.5, -2, -4; p / (p^2 + (x - q)^2) for p = 0.1, 1, 10 on the whole line and on [0, inf), and p = 1, q = 3; "
        "exp(-((x - q) / p)^2) / p on the whole line for p = 0.1, 1, 10 with q = 0 and p = 1 with q = 3, 10, and for p = 1, "
        "q = 0, 3 on [0, inf) and (-inf, 3]"
    ),
    grid=lambda: _codes(_INTEGRANDS_1D, _QUAD_INF_ROWS),
    mpmath_fn=_mp_quad,
    scipy_name="scipy.integrate.quad",
    scipy_fn=_sc_quad,
)

DBLQUAD = Spec(
    name="dblquad",
    description=(
        "Integral of a function f(x, y) over the rectangle a <= x <= b, c <= y <= d "
        "(scipy.integrate.dblquad with constant inner limits) at a requested accuracy of 1e-10. "
        "Input kind is a code for the integrand f, with parameters p and q: 0 x^p y^q; 1 e^(p x y); "
        "2 1 + cos(p x + q y); 3 exp(-((x - q)^2 + (y - q)^2) / p^2) / p^2; 4 p / (p^2 + x^2 + "
        "y^2)^(3/2); 5 |x - y|; 6 1 / (p + x + y). Reference: the closed form at the double inputs"
    ),
    inputs=("kind", "p", "q", "a", "b", "c", "d"),
    tolerance=1e-9,
    tolerance_reason=(
        _QUAD_TOLERANCE_TEXT
        + "SciPy fails 2 points, both of |x - y|, by 2.4e-8 (its own estimate says 1.5e-9 at most); its "
        "worst error elsewhere is below 1e-12"
    ),
    grid_description=(
        "On the unit square: 1, x y, x^2 y, x^3, sqrt(x y), x^1.5 y, 1 / sqrt(x), 1 / sqrt(x y); e^(p x y), "
        "p = -1, 1, 3; waves with p, q from 1 to 50; bell curves of width 1 down to 0.1; the "
        "solid-angle integrand (kind 4) with p = 1 and 0.1; |x - y|; 1 / (p + x + y), p = 1 and 0.1. On other rectangles: "
        "1, x y and x^2 y on [0, 2] x [-1, 2], e^(-x y) on [0, 5]^2, waves on [0, 3] x [0, 2] and "
        "[-1, 1]^2, bell curves on [-1, 1]^2 and [-5, 5]^2, kind 4 with p = 3, 1, 0.3 and 0.1 on [-1, 1]^2, |x - y| on "
        "[0, 1] x [0, 2]"
    ),
    grid=lambda: _codes(_INTEGRANDS_2D, _DBLQUAD_ROWS),
    mpmath_fn=_mp_dblquad,
    scipy_name="scipy.integrate.dblquad",
    scipy_fn=_sc_dblquad,
)


# The composite trapezoid and Simpson rules (roadmap step 4, part 105): of sampled values,
# as SciPy takes them, and of a function on equal steps, as the crates take it. The exact
# value is that of the rule, not of the integral it approximates.


def _u_samples(n: int) -> tuple[float, ...]:
    return tuple((7919 * i % 1000) / 1000 for i in range(n))


_RULE_SHORT = (
    *(_u_samples(n) for n in (3, 5, 11, 31, 101)),
    tuple(float(i * i) for i in range(11)),
    tuple(1 / (1 + (i - 50) ** 2 / 100) for i in range(101)),  # a peak
    tuple((7919 * i % 1000 - 500) / 1000 for i in range(31)),  # both signs
    (0.0,) * 5,
)
# Two and four samples, and more even numbers: a trapezoid only.
_TRAPEZOID_SHORT = ((0.3, 0.1), *(_u_samples(n) for n in (4, 10, 30, 100)))
_RULE_STEPS = (0.1, 1e-6, 3600.0)
_RULE_SIZES = ("1e-300", "1e-160", "1e160", "1e300")
_RULE_EXTREMES = (
    ((5e-324, 1e-323, 5e-324), 1.0),
    ((1e308, 1.5e308, 1.2e308), 0.1),  # the sum of the samples is above the largest double
    ((1e308, 1.5e308, 1.2e308), 1.0),  # and so is the result
)
# Long samples: a short pattern and how often it is repeated.
_RULE_LONG = (
    ((1.0,), (1_000_001,), 1.0),
    ((0.1,), (101, 1001, 10_001, 100_001, 1_000_001), 1.0),
    ((101.3,), (10_001, 100_001), 0.01),
    (tuple(i / 10 for i in range(1, 8)), (1001, 10_001, 100_001), 1.0),
    ((20.1, 20.4, 19.8), (1001, 10_001, 100_001), 1.0),
    (_u_samples(101), (101, 1001), 1.0),
)


def _sampled_rule_grid() -> list[tuple[tuple[float, ...], float, float]]:
    scaled = _u_samples(11)
    return [
        *((y, 1.0, 1.0) for y in _RULE_SHORT),
        *((scaled, 1.0, dx) for dx in _RULE_STEPS),
        *((tuple(float(Fraction(s) * Fraction(repr(v))) for v in scaled), 1.0, 1.0)
          for s in _RULE_SIZES),
        *((y, 1.0, dx) for y, dx in _RULE_EXTREMES),
        *((y, float(k), dx) for y, repeats, dx in _RULE_LONG for k in repeats),
    ]  # fmt: skip


def _mp_trapezoid(y, repeats, dx) -> mpmath.mpf:
    return dx * (repeats * mpmath.fsum(y) - (y[0] + y[-1]) / 2)


def _mp_simpson(y, repeats, dx) -> mpmath.mpf:
    """An odd number of samples, so an odd pattern length and an odd number of repeats:
    sample k of the pattern has an even place in (repeats + 1) / 2 of them if k is even and
    in one fewer if k is odd. Weights 2 at even places, 4 at odd ones, 1 at both ends."""
    more, fewer = (repeats + 1) / 2, (repeats - 1) / 2
    total = mpmath.fsum(
        v * (2 * more + 4 * fewer if k % 2 == 0 else 2 * fewer + 4 * more) for k, v in enumerate(y)
    )
    return dx * (total - y[0] - y[-1]) / 3


def _sc_trapezoid(y: list[float], repeats: float, dx: float) -> float:
    return float(si.trapezoid(np.tile(y, int(repeats)), dx=dx))


def _sc_simpson(y: list[float], repeats: float, dx: float) -> float:
    return float(si.simpson(np.tile(y, int(repeats)), dx=dx))


# (kind, parameters, ranges, numbers of steps), the integrands of the quad datasets.
_FEW_STEPS = (2, 10, 100, 1000)
_RULE_ROWS = (
    ("power", tuple((e, 0.0) for e in (0.0, 1.0, 2.0, 3.0, 0.5)), (_UNIT,), _FEW_STEPS),
    ("power", ((-1.0, 0.0),), ((1.0, 2.0), (1.0, 100.0)), _FEW_STEPS),
    ("exp", ((-1.0, 0.0), (3.0, 0.0)), (_UNIT,), _FEW_STEPS),
    ("exp", ((-0.01, 0.0),), ((1000.0, 1100.0),), _FEW_STEPS),
    ("wave", ((1.0, 0.0), (10.0, 0.0)), (_UNIT, (0.0, 10.0)), _FEW_STEPS),
    ("lorentz", ((1.0, 0.0), (0.1, 0.0)), ((-1.0, 1.0),), _FEW_STEPS),
    ("lorentz", ((0.1, 0.3),), (_UNIT,), _FEW_STEPS),
    ("gauss", ((1.0, 0.0),), ((-5.0, 5.0),), _FEW_STEPS),
    ("gauss", ((0.1, 0.5),), (_UNIT,), _FEW_STEPS),
    ("kink", ((0.0, 0.3),), (_UNIT,), _FEW_STEPS),
    ("circle", ((0.0, 0.0),), ((-1.0, 1.0),), _FEW_STEPS),
    ("exp", ((-1.0, 0.0), (1e-8, 0.0)), (_UNIT,), (10**4, 10**5, 10**6)),
    ("wave", ((10.0, 0.0),), (_UNIT,), (10**4, 10**5, 10**6)),
    # Limits the other way round: the step is negative.
    ("power", ((2.0, 0.0),), ((1.0, 0.0),), (10,)),
    ("exp", ((-1.0, 0.0),), ((1.0, 0.0),), (10,)),
)  # fmt: skip
_RULE_DIRECT = 1000  # steps up to which the reference adds up every term


def _function_rule_grid() -> list[tuple[float, ...]]:
    return [
        (*point, float(n))
        for *row, steps in _RULE_ROWS
        for point in _codes(_INTEGRANDS_1D, (row,))
        for n in steps
    ]


def _mp_integrand_1d(kind: float, p, q, x):
    """The one-variable integrand at high precision (no step: it is not in the grid)."""
    match _INTEGRANDS_1D[int(kind)]:
        case "power":
            return x**p
        case "exp":
            return mpmath.exp(p * x)
        case "wave":
            return 1 + mpmath.cos(p * x)
        case "lorentz":
            return p / (p * p + (x - q) ** 2)
        case "gauss":
            return mpmath.exp(-(((x - q) / p) ** 2)) / p
        case "kink":
            return abs(x - q)
        case _:
            return mpmath.sqrt(1 - x * x)


def _mp_trapezoid_closed(kind, p, a, b, n) -> mpmath.mpf:
    """The rule for e^(p x) and 1 + cos(p x), whose terms are geometric sums."""
    h = (b - a) / n
    if _INTEGRANDS_1D[int(kind)] == "exp":
        return h / 2 * mpmath.coth(p * h / 2) * (mpmath.exp(p * b) - mpmath.exp(p * a))
    return b - a + h / 2 * mpmath.cot(p * h / 2) * (mpmath.sin(p * b) - mpmath.sin(p * a))


def _mp_trapezoid_function(kind, p, q, a, b, n) -> mpmath.mpf:
    if n > _RULE_DIRECT:
        return _mp_trapezoid_closed(kind, p, a, b, n)
    inner = mpmath.fsum(_mp_integrand_1d(kind, p, q, a + i * (b - a) / n) for i in range(1, int(n)))
    ends = _mp_integrand_1d(kind, p, q, a) + _mp_integrand_1d(kind, p, q, b)
    return (b - a) / n * (inner + ends / 2)


def _mp_simpson_function(kind, p, q, a, b, n) -> mpmath.mpf:
    """Simpson's rule is (4 T_n - T_(n/2)) / 3 with T_n the trapezoid rule on n steps."""
    fine = _mp_trapezoid_function(kind, p, q, a, b, n)
    return (4 * fine - _mp_trapezoid_function(kind, p, q, a, b, n / 2)) / 3


def _function_samples(kind, p, q, a, b, n) -> tuple[list[float], float]:
    h = (b - a) / n
    return [_integrand_1d(kind, p, q, a + i * h) for i in range(int(n))] + [
        _integrand_1d(kind, p, q, b)
    ], h


def _sc_trapezoid_function(kind, p, q, a, b, n) -> float:
    y, h = _function_samples(kind, p, q, a, b, n)
    return float(si.trapezoid(y, dx=h))


def _sc_simpson_function(kind, p, q, a, b, n) -> float:
    y, h = _function_samples(kind, p, q, a, b, n)
    return float(si.simpson(y, dx=h))


_RULE_TOLERANCE_TEXT = (
    "A careful method (a pairwise or compensated sum of the n weighted samples) is off by up to "
    "about (C (log2 n + 4) + 3) 2^-53 with C = sum of |w_i y_i| / |sum of w_i y_i|, however long the "
    "sample. "
)
_RULE_SAMPLES_TEXT = (
    "u_i = ((7919 i) mod 1000) / 1000 for n = 3, 5, 11, 31, 101; i^2, i = 0..10; the peak 1 / (1 + (i - "
    "50)^2 / 100), i = 0..100; u_i - 0.5, n = 31, with both signs (C = 7.3 and 5.0); five zeros; u_i, n = 11, with dx = 0.1, "
    "1e-6 and 3600, and times 1e-300, 1e-160, 1e160 and 1e300; (5e-324, 1e-323, 5e-324); (1e308, 1.5e308, "
    "1.2e308) with dx = 0.1, where the sum is above the largest double but the result is not, "
    "and with dx = 1, where both are (tagged overflow). Long samples, a pattern repeated: 1 a million and one times; "
    "0.1 repeated 101, 1001, 10001, 100001 and 1000001 times; 101.3 repeated 10001 and 100001 times with dx = 0.01; "
    "(0.1, 0.2, ..., 0.7) and (20.1, 20.4, 19.8) repeated 1001, 10001 and 100001 times; u_i, n = 101, "
    "repeated 101 and 1001 times"
)
_RULE_FUNCTION_TOLERANCE_TEXT = (
    "As for the sampled rule, plus what rounding the nodes costs, about 3 max(|a|, |b|) 2^-53 "
    "times the mean of |f'| over the mean of |f|. "
)
_RULE_FUNCTION_TEXT = (
    "Input kind is a code for the function f, with parameters p and q, as for quad: 0 x^p; 2 e^(p x); 3 1 + "
    "cos(p x); 4 p / (p^2 + (x - q)^2); 5 exp(-((x - q) / p)^2) / p; 6 |x - q|; 8 sqrt(1 - x^2). "
    "Reference: the rule's exact value on the exact nodes a + i (b - a) / n, not the "
    "integral it approximates"
)
_RULE_FUNCTION_GRID_TEXT = (
    "n = 2, 10, 100, 1000 steps: x^p on [0, 1], p = 0, 1, 2, 3, 0.5; 1 / x on [1, 2] and [1, 100]; e^-x and "
    "e^(3 x) on [0, 1], e^(-x / 100) on [1000, 1100]; 1 + cos(p x), p = 1 and 10, on [0, 1] and [0, 10]; "
    "peaks p / (p^2 + (x - q)^2) of width 1 and 0.1 at 0 on [-1, 1] and of width 0.1 at 0.3 on [0, 1]; bell curves "
    "of width 1 on [-5, 5] and 0.1 on [0, 1]; |x - 0.3| on [0, 1]; sqrt(1 - x^2) on [-1, 1]. n = 1e4, "
    "1e5, 1e6: e^-x, e^(1e-8 x) and 1 + cos(10 x) on [0, 1]. Limits exchanged, n = 10: x^2 and e^-x "
    "from 1 to 0"
)

TRAPEZOID = Spec(
    name="trapezoid",
    description=(
        "Composite trapezoid rule for equally spaced samples, dx (y_0 / 2 + y_1 + ... + y_(n-2) + "
        "y_(n-1) / 2), of the sample y repeated `repeats` times (scipy.integrate.trapezoid with dx)"
    ),
    inputs=("y", "repeats", "dx"),
    tolerance=1e-13,
    tolerance_reason=(
        _RULE_TOLERANCE_TEXT
        + "The largest bound on this grid is 7.7e-15 (the sample with both signs); 1e-13, the usual tolerance, is "
        "above it (tested, also with a plain double evaluation). SciPy fails 1 point, inf where "
        "the sum of two samples overflows; its worst error elsewhere is 3.9e-16"
    ),
    grid_description=(
        f"{_RULE_SAMPLES_TEXT}. With an even number of samples: (0.3, 0.1) and u_i for n = 4, 10, "
        "30, 100. Left out: samples whose areas cancel to almost 0, unequal steps (no crate "
        "takes them) and a single sample"
    ),
    grid=lambda: [*((y, 1.0, 1.0) for y in _TRAPEZOID_SHORT), *_sampled_rule_grid()],
    mpmath_fn=_mp_trapezoid,
    scipy_name="scipy.integrate.trapezoid",
    scipy_fn=_sc_trapezoid,
)

SIMPSON = Spec(
    name="simpson",
    description=(
        "Composite Simpson rule for an odd number of equally spaced samples, dx / 3 (y_0 + 4 y_1 + "
        "2 y_2 + ... + 4 y_(n-2) + y_(n-1)), of the sample y repeated `repeats` times "
        "(scipy.integrate.simpson with dx)"
    ),
    inputs=("y", "repeats", "dx"),
    tolerance=1e-13,
    tolerance_reason=(
        _RULE_TOLERANCE_TEXT
        + "The largest bound on this grid is 5.3e-15 (the sample with both signs); 1e-13, the usual tolerance, is "
        "above it (tested, also with a plain double evaluation). SciPy fails 1 point, inf where "
        "the weighted sum overflows; its worst error elsewhere is 3.9e-16"
    ),
    grid_description=(
        f"{_RULE_SAMPLES_TEXT}. Left out: samples whose areas cancel to almost 0, unequal steps and "
        "an even number of samples (no crate takes them)"
    ),
    grid=_sampled_rule_grid,
    mpmath_fn=_mp_simpson,
    scipy_name="scipy.integrate.simpson",
    scipy_fn=_sc_simpson,
)

TRAPEZOID_FUNCTION = Spec(
    name="trapezoid_function",
    description=(
        "Composite trapezoid rule for a function f(x) on n equal steps from a to b "
        "(scipy.integrate.trapezoid of f at a + i h with dx = h = (b - a) / n). "
        f"{_RULE_FUNCTION_TEXT}"
    ),
    inputs=("kind", "p", "q", "a", "b", "n"),
    tolerance=1e-13,
    tolerance_reason=(
        _RULE_FUNCTION_TOLERANCE_TEXT
        + "The largest bound on this grid is 2.3e-14; 1e-13, the usual tolerance, is "
        "above it (tested, also with a plain double evaluation). SciPy's worst error is 4.5e-16"
    ),
    grid_description=_RULE_FUNCTION_GRID_TEXT,
    grid=_function_rule_grid,
    mpmath_fn=_mp_trapezoid_function,
    scipy_name="scipy.integrate.trapezoid",
    scipy_fn=_sc_trapezoid_function,
)

SIMPSON_FUNCTION = Spec(
    name="simpson_function",
    description=(
        "Composite Simpson rule for a function f(x) on n equal steps from a to b, n even "
        "(scipy.integrate.simpson of f at a + i h with dx = h = (b - a) / n). "
        f"{_RULE_FUNCTION_TEXT}"
    ),
    inputs=("kind", "p", "q", "a", "b", "n"),
    tolerance=1e-13,
    tolerance_reason=(
        _RULE_FUNCTION_TOLERANCE_TEXT
        + "The largest bound on this grid is 2.3e-14; 1e-13, the usual tolerance, is "
        "above it (tested, also with a plain double evaluation). SciPy's worst error is 3.6e-16"
    ),
    grid_description=_RULE_FUNCTION_GRID_TEXT,
    grid=_function_rule_grid,
    mpmath_fn=_mp_simpson_function,
    scipy_name="scipy.integrate.simpson",
    scipy_fn=_sc_simpson_function,
)


# --- interpolation: CubicSpline, PchipInterpolator, interp1d (roadmap step 4, part 106) ---
#
# Every interpolant here is a rational function of its inputs, so the reference is computed
# in exact fractions and rounded once. Unknowns are the slopes d_i at the data points; with
# h_i = x_(i+1) - x_i and the secants m_i = (y_(i+1) - y_i) / h_i they solve A d = B m + c,
# from which every piece follows. Codes for the end conditions, as in the inputs `left` and
# `right`: 0 not-a-knot, 1 first derivative given, 2 second derivative given, 3 periodic.

_KNOT, _FIRST, _SECOND, _PERIODIC = 0.0, 1.0, 2.0, 3.0


def _exact(values) -> list[Fraction]:
    return [Fraction(*mpmath.mpf(v).as_integer_ratio()) for v in values]


def _solve_rows(rows: list[dict], rhs: list[list]) -> list[list]:
    """The solution of a sparse system (one {column: entry} per row) for several right-hand
    sides, by elimination without row exchanges: every leading block of the systems below is
    regular. Works for fractions and for mpmath numbers."""
    rows, rhs = [dict(r) for r in rows], [list(b) for b in rhs]
    n = len(rows)
    for k in range(n):
        for i in range(k + 1, n):
            if k not in rows[i]:
                continue
            w = rows[i].pop(k) / rows[k][k]
            for col, v in rows[k].items():
                if col > k:
                    rows[i][col] = rows[i].get(col, 0) - w * v
            rhs[i] = [b - w * a for b, a in zip(rhs[i], rhs[k], strict=True)]
    for k in reversed(range(n)):
        for col, v in rows[k].items():
            if col > k:
                rhs[k] = [b - v * a for b, a in zip(rhs[k], rhs[col], strict=True)]
        rhs[k] = [b / rows[k][k] for b in rhs[k]]
    return rhs


def _slope_system(h, left, left_value, right, right_value, degree=3):
    """Rows of A and of B (each {column: entry}) and c for the slopes d of the interpolating
    spline. Inside, the second derivative (degree 3) is continuous at x_i:
    h_i d_(i-1) + 2 (h_(i-1) + h_i) d_i + h_(i-1) d_(i+1) = 3 (h_i m_(i-1) + h_(i-1) m_i).
    For the quadratic spline with its breaks halfway between the data points, as interp1d
    has, the factors 2 and 3 become 3 and 4."""
    n = len(h) + 1
    mid, right_side = (2, 3) if degree == 3 else (3, 4)
    if left == _PERIODIC:
        a, b = [], []
        for i in range(n - 1):
            before, after = h[i - 1], h[i]
            row = {}
            for col, v in (((i - 1) % (n - 1), after), (i, mid * (before + after)),
                           ((i + 1) % (n - 1), before)):  # fmt: skip
                row[col] = row.get(col, 0) + v
            a.append(row)
            b.append({(i - 1) % (n - 1): right_side * after})
            b[-1][i] = b[-1].get(i, 0) + right_side * before
        return a, b, [Fraction(0)] * (n - 1)
    one = Fraction(1)
    a, b, c = [None] * n, [None] * n, [Fraction(0)] * n
    for i in range(1, n - 1):
        a[i] = {i - 1: h[i], i: mid * (h[i - 1] + h[i]), i + 1: h[i - 1]}
        b[i] = {i - 1: right_side * h[i], i: right_side * h[i - 1]}
    # A straight line through two points; a parabola through three.
    parabola = degree == 2 or (n == 3 and left == right == _KNOT)
    for end, near, far, code, value, sign in (
        (0, 0, 1, left, left_value, -1),
        (n - 1, n - 2, n - 3, right, right_value, 1),
    ):
        inner = end - sign  # the neighbouring data point
        if n == 2 and code == _KNOT:
            a[end], b[end] = {end: one}, {0: one}
        elif parabola:  # the slope is linear over the end interval
            a[end], b[end] = {end: one, inner: one}, {near: 2 * one}
        elif code == _KNOT:
            both = h[near] + h[far]
            a[end] = {end: h[far], inner: both}
            b[end] = {near: (h[near] + 2 * both) * h[far] / both, far: h[near] ** 2 / both}
        elif code == _FIRST:
            a[end], b[end], c[end] = {end: one}, {}, value
        else:
            a[end], b[end], c[end] = (
                {end: 2 * one, inner: one},
                {near: 3 * one},
                sign * value * h[near] / 2,
            )
    return a, b, c


def _secants(x, y):
    h = [b - a for a, b in itertools.pairwise(x)]
    return h, [(b - a) / g for (a, b), g in zip(itertools.pairwise(y), h, strict=True)]


def _spline_slopes(x, y, left, left_value, right, right_value, degree=3) -> list[Fraction]:
    h, m = _secants(x, y)
    a, b, c = _slope_system(h, left, left_value, right, right_value, degree)
    rhs = [[sum(v * m[j] for j, v in r.items()) + e] for r, e in zip(b, c, strict=True)]
    d = [v[0] for v in _solve_rows(a, rhs)]
    return [*d, d[0]] if left == _PERIODIC else d


def _slope_sizes(slopes: list[Fraction]) -> list[mpmath.mpf]:
    return [abs(_mp_fraction(d)) for d in slopes]


def _pchip_slopes(x, y, sizes=False) -> list[Fraction]:
    """Fritsch and Butland's slopes (SIAM J. Sci. Stat. Comput. 5, 1984), as SciPy documents
    them: 0 where the secants change sign or one is 0, else their weighted harmonic mean; at
    the ends Moler's three-point formula (Numerical Computing with MATLAB, section 3.6). With
    sizes=True the sum of the absolute terms instead."""
    h, m = _secants(x, y)
    if len(h) == 1:
        return [abs(m[0]) if sizes else m[0]] * 2

    def end(h0, h1, m0, m1):
        d = ((2 * h0 + h1) * m0 - h0 * m1) / (h0 + h1)
        if d * m0 <= 0:
            d = Fraction(0)
        elif m0 * m1 <= 0 and abs(d) > 3 * abs(m0):
            d = 3 * m0
        return ((2 * h0 + h1) * abs(m0) + h0 * abs(m1)) / (h0 + h1) if sizes else d

    d = [end(h[0], h[1], m[0], m[1])]
    for (h0, h1), (m0, m1) in zip(itertools.pairwise(h), itertools.pairwise(m), strict=True):
        w0, w1 = 2 * h1 + h0, h1 + 2 * h0
        inner = Fraction(0) if m0 * m1 <= 0 else (w0 + w1) / (w0 / m0 + w1 / m1)
        d.append(abs(inner) if sizes else inner)
    return [*d, end(h[-1], h[-2], m[-1], m[-2])]


def _piece(x, q) -> int:
    """The interval [x_i, x_(i+1)) that holds q; the first or last one outside the data."""
    return min(max(sum(v <= q for v in x) - 1, 0), len(x) - 2)


def _cubic_terms(x, y, d, i, sizes=None):
    """Coefficients of u^0 .. u^3, u = q - x_i, of the cubic on interval i with the slopes d.
    With `sizes` (the slopes' sizes) the sum of the absolute terms of each instead."""
    h, m = x[i + 1] - x[i], (y[i + 1] - y[i]) / (x[i + 1] - x[i])
    if sizes is None:
        return [y[i], d[i], (3 * m - 2 * d[i] - d[i + 1]) / h, (d[i] + d[i + 1] - 2 * m) / h**2]
    h, m, s, t = _mp_fraction(h), abs(_mp_fraction(m)), sizes[i], sizes[i + 1]
    return [abs(_mp_fraction(y[i])), s, (3 * m + 2 * s + t) / h, (s + t + 2 * m) / h**2]


def _cubic_values(x, y, d, xq, nu=0) -> list[mpmath.mpf]:
    out = []
    for q in xq:
        i = _piece(x, q)
        u = q - x[i]
        terms = _cubic_terms(x, y, d, i)
        out.append(
            _mp_fraction(
                sum(
                    (math.perm(k, nu) * terms[k] * u ** (k - nu) for k in range(nu, 4)), Fraction(0)
                )
            )
        )
    return out


def _round_up(s) -> float:
    """A scale to three digits, enough for an allowance."""
    return float(mpmath.nstr(mpmath.mpf(s) * mpmath.mpf("1.005"), 3))


def _cubic_scales(x, y, sizes, xq, nu=0, moved=None) -> list[float]:
    """The sum of the absolute terms c_k u^k with u the distance to the data point on the left,
    or the interval's width if that is larger: also a sound evaluation leaves rounding of
    that size next to a data point, where the terms themselves vanish (a sum of B-splines,
    for example). `moved` adds what rounding a wrapped point (periodic) costs, |q - x_0| times
    the size of the next derivative."""
    out = []
    for j, q in enumerate(xq):
        i = _piece(x, q)
        u = _mp_fraction(max(abs(q - x[i]), x[i + 1] - x[i]))
        terms = _cubic_terms(x, y, None, i, sizes)

        def size(nu, u=u, terms=terms):
            return mpmath.fsum(math.perm(k, nu) * terms[k] * u ** (k - nu) for k in range(nu, 4))

        s = size(nu)
        if moved is not None:
            s += moved[j] * size(nu + 1)
        out.append(_round_up(s))
    return out


def _wrapped(x, xq) -> list[Fraction]:
    return [x[0] + (q - x[0]) % (x[-1] - x[0]) for q in xq]


def _spline_points(x, xq, left):
    """The points to evaluate at and, for a periodic spline, how far they were moved."""
    if left != _PERIODIC:
        return xq, None
    return _wrapped(x, xq), [abs(_mp_fraction(q - x[0])) for q in xq]


def _mp_cubic_spline(x, y, left, left_value, right, right_value, xq, nu=0) -> list[mpmath.mpf]:
    x, y, xq, ends = _exact(x), _exact(y), _exact(xq), _exact((left_value, right_value))
    d = _spline_slopes(x, y, left, ends[0], right, ends[1])
    return _cubic_values(x, y, d, _spline_points(x, xq, left)[0], int(nu))


def _cubic_spline_scales(x, y, left, left_value, right, right_value, xq, nu=0) -> dict:
    x, y, xq, ends = _exact(x), _exact(y), _exact(xq), _exact((left_value, right_value))
    with mpmath.workdps(40):
        sizes = _slope_sizes(_spline_slopes(x, y, left, ends[0], right, ends[1]))
        points, moved = _spline_points(x, xq, left)
        return {"y": _cubic_scales(x, y, sizes, points, int(nu), moved)}


def _sc_spline(x, y, left, left_value, right, right_value) -> sp.CubicSpline:
    if left == _PERIODIC:
        return sp.CubicSpline(x, y, bc_type="periodic")
    ends = tuple(
        "not-a-knot" if code == _KNOT else (int(code), value)
        for code, value in ((left, left_value), (right, right_value))
    )
    return sp.CubicSpline(x, y, bc_type=ends)


def _sc_or_nan(fn, count: int) -> list[float]:
    """SciPy's values, NaN for each where it raises (its solver refuses infinities)."""
    try:
        return [float(v) for v in fn()]
    except (ValueError, np.linalg.LinAlgError):
        return [math.nan] * count


def _sc_cubic_spline(x, y, left, left_value, right, right_value, xq, nu=0) -> list[float]:
    ends = (left, left_value, right, right_value)
    return _sc_or_nan(lambda: _sc_spline(x, y, *ends)(xq, int(nu)), len(xq))


def _cubic_primitive(terms, u):
    return sum(t * u ** (k + 1) / (k + 1) for k, t in enumerate(terms))


def _integral_pieces(x, a, b):
    """(interval, from, to), measured from the interval's left end, of the way from a to b."""
    low, high = _piece(x, a), _piece(x, b)
    for i in range(low, high + 1):
        yield i, (a if i == low else x[i]) - x[i], (b if i == high else x[i + 1]) - x[i]


def _mp_cubic_spline_integral(x, y, left, left_value, right, right_value, a, b) -> list[mpmath.mpf]:
    x, y, ends = _exact(x), _exact(y), _exact((left_value, right_value))
    d = _spline_slopes(x, y, left, ends[0], right, ends[1])
    out = []
    for lo, hi in zip(_exact(a), _exact(b), strict=True):
        total = Fraction(0)
        for i, u, v in _integral_pieces(x, min(lo, hi), max(lo, hi)):
            terms = _cubic_terms(x, y, d, i)
            total += _cubic_primitive(terms, v) - _cubic_primitive(terms, u)
        out.append(_mp_fraction(total if lo <= hi else -total))
    return out


def _cubic_spline_integral_scales(x, y, left, left_value, right, right_value, a, b) -> dict:
    x, y, ends = _exact(x), _exact(y), _exact((left_value, right_value))
    with mpmath.workdps(40):
        sizes = _slope_sizes(_spline_slopes(x, y, left, ends[0], right, ends[1]))
        out = []
        for lo, hi in zip(_exact(a), _exact(b), strict=True):
            total = mpmath.mpf(0)
            for i, _, v in _integral_pieces(x, min(lo, hi), max(lo, hi)):
                total += _cubic_primitive(_cubic_terms(x, y, None, i, sizes), _mp_fraction(v))
            out.append(_round_up(total))
    return {"y": out}


def _sc_cubic_spline_integral(x, y, left, left_value, right, right_value, a, b) -> list[float]:
    ends = (left, left_value, right, right_value)

    def run():
        s = _sc_spline(x, y, *ends)
        return [s.integrate(lo, hi) for lo, hi in zip(a, b, strict=True)]

    return _sc_or_nan(run, len(a))


def _mp_pchip(x, y, xq) -> list[mpmath.mpf]:
    x, y = _exact(x), _exact(y)
    return _cubic_values(x, y, _pchip_slopes(x, y), _exact(xq))


def _pchip_scales(x, y, xq) -> dict:
    x, y = _exact(x), _exact(y)
    with mpmath.workdps(40):
        sizes = _slope_sizes(_pchip_slopes(x, y, sizes=True))
        return {"y": _cubic_scales(x, y, sizes, _exact(xq))}


def _sc_pchip(x, y, xq) -> list[float]:
    return _sc_or_nan(lambda: sp.PchipInterpolator(x, y)(xq), len(xq))


# The kinds of interp1d, by code.
_INTERP1D_KINDS = (
    "linear",
    "nearest",
    "nearest-up",
    "zero",
    "slinear",
    "quadratic",
    "cubic",
    "previous",
    "next",
)


def _quadratic_terms(x, y, d, i, q, sizes=None):
    """The quadratic spline of interp1d at q: its breaks lie halfway between the data points,
    except in the first and the last interval, which have none. The slope at the middle of
    interval i is e = 2 m_i - (d_i + d_(i+1)) / 2, and from the nearer data point the value
    is y + d u + (e - d) u^2 / (h / 2) / 2 with u the distance to it."""
    h, m = x[i + 1] - x[i], (y[i + 1] - y[i]) / (x[i + 1] - x[i])
    k = i if 2 * q <= x[i] + x[i + 1] else i + 1
    u, other = q - x[k], 2 * i + 1 - k
    toward = 1 if k == i else -1  # to the middle
    if sizes is None:
        e = 2 * m - (d[i] + d[i + 1]) / 2
        return y[k] + d[k] * u + toward * (e - d[k]) / h * u * u
    u, h, m = _mp_fraction(max(abs(u), h / 2)), _mp_fraction(h), abs(_mp_fraction(m))
    bend = 2 * m + (3 * sizes[k] + sizes[other]) / 2
    return abs(_mp_fraction(y[k])) + sizes[k] * u + bend / h * u * u


def _interp1d_step(kind: str, x, y, q):
    n = len(x)
    at_or_below = sum(v <= q for v in x)
    match kind:
        case "previous" | "zero":
            return y[max(at_or_below - 1, 0)]
        case "next":
            return y[min(sum(v < q for v in x), n - 1)]
        case _:  # the nearest point; halfway, the lower one, or the upper one
            i = _piece(x, q)
            twice, both = 2 * q, x[i] + x[i + 1]
            return y[i + 1 if twice > both or (twice == both and kind == "nearest-up") else i]


def _sorted_data(x, y) -> tuple[list[Fraction], list[Fraction]]:
    """interp1d takes the data in any order."""
    pairs = sorted(zip(_exact(x), _exact(y), strict=True))
    return [a for a, _ in pairs], [b for _, b in pairs]


def _mp_interp1d(kind, x, y, xq) -> list[mpmath.mpf]:
    (x, y), xq, kind = _sorted_data(x, y), _exact(xq), _INTERP1D_KINDS[int(kind)]
    ends = (_KNOT, Fraction(0)) * 2
    match kind:
        case "linear" | "slinear":
            _, m = _secants(x, y)
            pieces = ((_piece(x, q), q) for q in xq)
            return [_mp_fraction(y[i] + m[i] * (q - x[i])) for i, q in pieces]
        case "cubic":
            return _cubic_values(x, y, _spline_slopes(x, y, *ends), xq)
        case "quadratic":
            d = _spline_slopes(x, y, *ends, degree=2)
            return [_mp_fraction(_quadratic_terms(x, y, d, _piece(x, q), q)) for q in xq]
        case _:
            return [_mp_fraction(_interp1d_step(kind, x, y, q)) for q in xq]


def _interp1d_scales(kind, x, y, xq) -> dict:
    (x, y), xq, kind = _sorted_data(x, y), _exact(xq), _INTERP1D_KINDS[int(kind)]
    ends = (_KNOT, Fraction(0)) * 2
    with mpmath.workdps(40):
        match kind:
            case "linear" | "slinear":
                _, m = _secants(x, y)
                pieces = ((_piece(x, q), q) for q in xq)
                out = [_mp_fraction(abs(y[i]) + abs(m[i] * (q - x[i]))) for i, q in pieces]
            case "cubic":
                return {"y": _cubic_scales(x, y, _slope_sizes(_spline_slopes(x, y, *ends)), xq)}
            case "quadratic":
                sizes = _slope_sizes(_spline_slopes(x, y, *ends, degree=2))
                out = [_quadratic_terms(x, y, None, _piece(x, q), q, sizes) for q in xq]
            case _:
                return {"y": [0.0] * len(xq)}  # one of the data values, exactly
        return {"y": [_round_up(v) for v in out]}


def _sc_interp1d(kind, x, y, xq, **options) -> list[float]:
    kind = _INTERP1D_KINDS[int(kind)]
    return _sc_or_nan(lambda: sp.interp1d(x, y, kind=kind, **options)(xq), len(xq))


def _sc_interp1d_extrapolate(kind, x, y, xq) -> list[float]:
    return _sc_interp1d(kind, x, y, xq, fill_value="extrapolate")


# (x, y) by name: even, uneven, graded and long grids, and an end interval that is much
# narrower than the data's range.
_CURVES = {
    "even5": ((0.0, 1.0, 2.0, 3.0, 4.0), (0.3, -1.2, 0.8, 2.5, 0.3)),
    "even8": (
        tuple(i / 10 for i in range(8)),
        (0.71, 0.12, 0.94, 0.35, 0.58, 0.06, 0.83, 0.71),
    ),
    "uneven5": ((0.0, 1.0, 1.5, 3.5, 4.0), (0.3, -1.2, 0.8, 2.5, 0.3)),
    "uneven8": (
        (0.13, 0.5, 1.4, 1.75, 3.1, 4.0, 4.6, 6.2),
        (2.1, -0.7, 0.4, 1.9, -1.3, 0.2, 3.3, 2.1),
    ),
    "graded": (
        (0.0, 0.001, 0.003, 0.01, 0.03, 0.1, 0.4),
        (1.0, 1.2, 0.9, 1.7, 1.1, 0.4, 1.0),
    ),
    "narrow": ((0.0, 1.0, 2.5, 4.0, 6.0, 6.01), (5.0, 6.5, 6.1, 7.2, 5.02, 5.0)),
    "rising": (
        (0.0, 0.7, 1.1, 2.6, 3.0, 4.9, 5.3),
        (0.0, 0.1, 0.45, 2.2, 2.9, 7.75, 9.1),
    ),
    "flat": ((-3.0, -1.0, 0.0, 0.5, 2.0, 3.5, 4.0), (1.0, 1.0, 1.0, 2.5, 2.5, 4.0, 3.5)),
    "long": (
        tuple(i + (7919 * i % 1000) / 2000 for i in range(30)),
        tuple((6101 * i % 1000) / 500 - 1 for i in range(30)),
    ),
}
_SHORT_CURVES = {
    "two": ((1.0, 3.0), (2.0, -1.0)),
    "three": ((0.0, 1.0, 3.0), (1.0, 2.0, 0.5)),
    "four": ((0.0, 1.0, 2.0, 4.0), (0.0, 1.0, 0.0, 1.0)),  # finding 096's data
}
_END_CONDITIONS = {
    "not-a-knot": (_KNOT, 0.0, _KNOT, 0.0),
    "natural": (_SECOND, 0.0, _SECOND, 0.0),
    "clamped": (_FIRST, 0.0, _FIRST, 0.0),
    "first": (_FIRST, 0.7, _FIRST, -1.3),
    "second": (_SECOND, -0.5, _SECOND, 2.0),
    "knot-first": (_KNOT, 0.0, _FIRST, -1.3),
    "second-knot": (_SECOND, 0.0, _KNOT, 0.0),
    "first-second": (_FIRST, 0.7, _SECOND, 2.0),
}
_PERIODIC_ENDS = (_PERIODIC, 0.0, _PERIODIC, 0.0)
_CURVE_SIZES = ("1e-300", "1e-160", "1e160", "1e300")
_CURVE_STEPS = ("1e-160", "1e-100", "1e100", "1e160")


def _times(values, factor: str) -> tuple[float, ...]:
    return tuple(float(Fraction(factor) * Fraction(repr(v))) for v in values)


def _plus(values, offset: float) -> tuple[float, ...]:
    return tuple(float(Fraction(offset) + Fraction(repr(v))) for v in values)


def _moved_curves() -> list[tuple[tuple[float, ...], tuple[float, ...]]]:
    """Data scaled in y and in x, and data far from 0 in y and in x."""
    x, y = _CURVES["uneven5"]
    x2, y2 = _CURVES["narrow"]
    even, _ = _CURVES["even5"]
    return [
        *((x, _times(y, s)) for s in _CURVE_SIZES),
        *((_times(x, s), y) for s in _CURVE_STEPS),
        *((_times(even, s), y) for s in (_CURVE_STEPS[0], _CURVE_STEPS[-1])),
        (x, _plus(y, 1e8)),
        (_plus(x, 2.0**27), y),
        (x2, _plus(y2, 1e4)),
        (x2, _plus(y2, 1e8)),
    ]


def _spline_cases():
    """(x, y, left, left_value, right, right_value) of the CubicSpline datasets."""
    for name, (x, y) in _CURVES.items():
        few = name in ("rising", "flat", "long")
        for ends_name, ends in _END_CONDITIONS.items():
            if not few or ends_name in ("not-a-knot", "natural"):
                yield (x, y, *ends)
        if y[0] == y[-1]:
            yield (x, y, *_PERIODIC_ENDS)
    for x, y in _SHORT_CURVES.values():
        for ends_name in ("not-a-knot", "natural", "first", "second"):
            yield (x, y, *_END_CONDITIONS[ends_name])
    yield (*_SHORT_CURVES["three"], *_END_CONDITIONS["knot-first"])
    yield ((0.0, 1.0, 3.0), (1.0, 2.0, 1.0), *_PERIODIC_ENDS)
    yield ((0.0, 1.0, 3.0, 3.5), (1.0, 2.0, 0.5, 1.0), *_PERIODIC_ENDS)
    for x, y in _moved_curves():
        for ends_name in ("not-a-knot", "natural"):
            yield (x, y, *_END_CONDITIONS[ends_name])


_FRACTIONS = (0.5, 0.2, 0.9, 0.03, 0.65)


def _between(x, i: int, f: float) -> float:
    return float(Fraction(x[i]) + Fraction(repr(f)) * (Fraction(x[i + 1]) - Fraction(x[i])))


def _inner_points(x, knots=True, ties=True) -> tuple[float, ...]:
    """One point in every interval (every third of a long grid), at changing places, and
    three of the data points. Without `ties` a middle that is not exact is moved to 0.45:
    rounding would decide which data point is the nearer one."""
    points = []
    for i in range(0, len(x) - 1, 1 if len(x) <= 10 else 3):
        q = _between(x, i, _FRACTIONS[i % 5])
        exact = 2 * Fraction(q) == Fraction(x[i]) + Fraction(x[i + 1])
        if _FRACTIONS[i % 5] == 0.5 and not (ties or exact):
            q = _between(x, i, 0.45)
        points.append(q)
    return (*points, *((x[0], x[len(x) // 2], x[-1]) if knots else ()))


def _outer_points(x) -> tuple[float, ...]:
    """Half, 3 and 20 end intervals beyond each end, and half the data's range."""
    first, last, span = x[1] - x[0], x[-1] - x[-2], x[-1] - x[0]
    return (
        *(x[0] - v for v in (first / 2, 3 * first, 20 * first, span / 2)),
        *(x[-1] + v for v in (last / 2, 3 * last, 20 * last, span / 2)),
    )


def _integral_limits(x) -> tuple[tuple[float, ...], tuple[float, ...]]:
    """The whole range, part of one interval, a way across several, the same backwards, and
    from one data point to the next."""
    k = (len(x) - 1) // 2
    p, q, r = _between(x, 0, 0.2), _between(x, 0, 0.7), _between(x, len(x) - 2, 0.4)
    return (x[0], p, p, r, x[k]), (x[-1], q, r, p, x[k + 1])


def _cubic_spline_grid():
    return [(*case, _inner_points(case[0])) for case in _spline_cases()]


def _cubic_spline_extrapolate_grid():
    return [(*case, _outer_points(case[0])) for case in _spline_cases()]


def _cubic_spline_derivative_grid():
    # The third derivative jumps at the data points.
    return [
        (*case, _inner_points(case[0], knots=nu < 3), nu)
        for case in _spline_cases()
        if 1e-150 < case[0][1] - case[0][0] < 1e150  # beyond, x^-3 is out of range
        for nu in (1.0, 2.0, 3.0)
    ]


def _cubic_spline_integral_grid():
    return [(*case, *_integral_limits(case[0])) for case in _spline_cases()]


def _pchip_cases():
    return [*_CURVES.values(), *_SHORT_CURVES.values(), *_moved_curves()]


def _pchip_grid():
    return [(x, y, _inner_points(x)) for x, y in _pchip_cases()]


def _pchip_extrapolate_grid():
    return [(x, y, _outer_points(x)) for x, y in _pchip_cases()]


def _interp1d_cases():
    """(code of the kind, x, y); a spline of degree k needs k + 1 points."""
    unsorted = ((3.5, 0.0, 4.0, 1.5, 1.0), (2.5, 0.3, -0.4, 0.8, -1.2))
    curves = [*_CURVES.values(), unsorted, *_SHORT_CURVES.values(), *_moved_curves()]
    for code, kind in enumerate(_INTERP1D_KINDS):
        for x, y in curves:
            if len(x) > {"quadratic": 2, "cubic": 3}.get(kind, 1):
                yield float(code), x, y


def _interp1d_grid():
    return [(kind, x, y, _inner_points(sorted(x), ties=False)) for kind, x, y in _interp1d_cases()]


def _interp1d_extrapolate_grid():
    """previous has no value below the data and next none above."""
    sides = {"previous": slice(4, 8), "next": slice(0, 4)}
    return [
        (kind, x, y, _outer_points(sorted(x))[sides.get(_INTERP1D_KINDS[int(kind)], slice(8))])
        for kind, x, y in _interp1d_cases()
    ]


_SPLINE_INPUTS = ("x", "y", "left", "left_value", "right", "right_value")
_SPLINE_TEXT = (
    "Interpolating cubic spline (scipy.interpolate.CubicSpline) through the points (x_i, y_i). The end "
    "conditions `left` and `right` are codes: 0 not-a-knot, 1 the first derivative is "
    "left_value or right_value, 2 the second derivative is (natural: 2 with value 0), 3 "
    "periodic (both ends). Two points with not-a-knot ends give a straight line, three a parabola, as in SciPy"
)
_SPLINE_CASES_TEXT = (
    "Data (n points): even steps (5 and 8), uneven steps (5 and 8), steps growing from 0.001 to 0.3 (7), a last step of 0.01 beside "
    "steps of 1 to 2 (6), each with not-a-knot, natural, clamped (first derivatives 0), given first derivatives (0.7, -1.3), given second "
    "derivatives (-0.5, 2), three mixed pairs of ends and, where the first and last y agree, periodic; rising, partly flat and "
    "30-point data with not-a-knot and natural ends; 2, 3 and 4 points with four of the end conditions, 3 points with one mixed pair, "
    "3 and 4 points periodic. With not-a-knot and natural ends: the uneven 5 points with y times "
    "1e-300, 1e-160, 1e160 and 1e300, x times 1e-160, 1e-100, 1e100 and 1e160, y + 1e8 and x + 2^27, "
    "the even 5 points with x times 1e-160 and 1e160, and the data with the narrow last step with y + 1e4 and y + 1e8"
)
_INTERPOLATION_TOLERANCE = (
    "Every quantity comes from differences of the inputs, which double precision takes with "
    "one rounding each, so the distance of the data from 0 allows nothing. "
)
_SPLINE_TOLERANCE = (
    _INTERPOLATION_TOLERANCE
    + "What rounding costs a careful evaluation is about 10 x 2^-53 of the scale "
    "times the condition of the linear system for the slopes (componentwise: Higham, Accuracy and Stability of Numerical "
    "Algorithms, section 7.2), {condition} at most on this grid, so {bound}; 1e-13, the usual tolerance, is above it "
    "(tested, also with a plain double evaluation). "
)
_CUBIC_SCALE = (
    "sum of the absolute terms c_k {power}, k = {first}..3, of the cubic on the interval in powers of u, the distance to "
    "its left data point (or the interval's width if larger): c_0 = |y_i|, c_1 = |d_i|, c_2 = (3 |m_i| + 2 |d_i| + "
    "|d_(i+1)|) / h_i, c_3 = (|d_i| + |d_(i+1)| + 2 |m_i|) / h_i^2 with the slopes d at the data points and the secant m_i"
)
_SPLINE_SCALE = _CUBIC_SCALE.format(power="u^k", first=0) + ". Rounded up to three digits"
_PCHIP_SCALE = (
    _CUBIC_SCALE.format(power="u^k", first=0)
    + "; for d at the ends the absolute terms of the three-point formula. Rounded up to three digits"
)
_INNER_TEXT = (
    "Points xq: one in every interval (in every third of the 30-point data), at 0.5, 0.2, 0.9, 0.03 "
    "and 0.65 of its width in turn, then the first, the middle and the last data point"
)
_OUTER_TEXT = "Points xq: 0.5, 3 and 20 widths of the end interval and half the range of the data beyond each end"

CUBIC_SPLINE = Spec(
    name="cubic_spline",
    description=f"{_SPLINE_TEXT}. Output: its values at the points xq, all within the data",
    inputs=(*_SPLINE_INPUTS, "xq"),
    scale_formulas=(("y", _SPLINE_SCALE),),
    scale_fn=_cubic_spline_scales,
    tolerance=1e-13,
    tolerance_reason=(
        _SPLINE_TOLERANCE.format(condition="33", bound="3.7e-14")
        + "SciPy fails 8 points, x times 1e-160 and 1e160, where the square of a step underflows or "
        "overflows (NaN); its worst error elsewhere is 1.9e-16"
    ),
    grid_description=f"{_SPLINE_CASES_TEXT}. {_INNER_TEXT}",
    grid=_cubic_spline_grid,
    mpmath_fn=_mp_cubic_spline,
    scipy_name="scipy.interpolate.CubicSpline",
    scipy_fn=_sc_cubic_spline,
)

CUBIC_SPLINE_EXTRAPOLATE = Spec(
    name="cubic_spline_extrapolate",
    description=(
        f"{_SPLINE_TEXT}. Output: its values at the points xq outside the data, where the "
        "first or last cubic goes on; a periodic spline repeats (SciPy's defaults)"
    ),
    inputs=(*_SPLINE_INPUTS, "xq"),
    scale_formulas=(
        (
            "y",
            (
                f"{_SPLINE_SCALE}. For a periodic spline plus |xq - x_0| times the same sum for the "
                "first derivative: what rounding the wrapped point costs"
            ),
        ),
    ),
    scale_fn=_cubic_spline_scales,
    tolerance=1e-13,
    tolerance_reason=(
        _SPLINE_TOLERANCE.format(condition="33", bound="3.7e-14")
        + "SciPy fails 8 points, x times 1e-160 and 1e160 (NaN); its worst error elsewhere is 1.7e-15"
    ),
    grid_description=f"{_SPLINE_CASES_TEXT}. {_OUTER_TEXT}",
    grid=_cubic_spline_extrapolate_grid,
    mpmath_fn=_mp_cubic_spline,
    scipy_name="scipy.interpolate.CubicSpline",
    scipy_fn=_sc_cubic_spline,
)

CUBIC_SPLINE_DERIVATIVE = Spec(
    name="cubic_spline_derivative",
    description=f"{_SPLINE_TEXT}. Output: its derivative of order nu at the points xq within the data",
    inputs=(*_SPLINE_INPUTS, "xq", "nu"),
    scale_formulas=(
        (
            "y",
            _CUBIC_SCALE.format(power="k! / (k - nu)! u^(k - nu)", first="nu")
            + ". y itself is in none of the terms, so "
            "its distance from 0 allows nothing. Rounded up to three digits",
        ),
    ),
    scale_fn=_cubic_spline_scales,
    tolerance=1e-13,
    tolerance_reason=(
        _SPLINE_TOLERANCE.format(condition="31", bound="3.5e-14") + "SciPy's worst error is 1.7e-15"
    ),
    grid_description=(
        f"nu = 1, 2, 3. {_SPLINE_CASES_TEXT}; without x times 1e-160 and 1e160, where the third derivative is "
        f"no double. {_INNER_TEXT}; for nu = 3 without the data points, where it jumps"
    ),
    grid=_cubic_spline_derivative_grid,
    mpmath_fn=_mp_cubic_spline,
    scipy_name="scipy.interpolate.CubicSpline",
    scipy_fn=_sc_cubic_spline,
)

CUBIC_SPLINE_INTEGRAL = Spec(
    name="cubic_spline_integral",
    description=f"{_SPLINE_TEXT}. Output: its integrals from a_i to b_i, limits within the data",
    inputs=(*_SPLINE_INPUTS, "a", "b"),
    scale_formulas=(
        (
            "y",
            (
                "sum over the intervals on the way of the absolute terms c_k u^(k + 1) / (k + 1), k = 0..3, u the "
                "distance from the interval's left data point to where the way leaves it, c_k as for cubic_spline. "
                "Rounded up to three digits"
            ),
        ),
    ),
    scale_fn=_cubic_spline_integral_scales,
    tolerance=1e-13,
    tolerance_reason=(
        _SPLINE_TOLERANCE.format(condition="37", bound="4.2e-14")
        + "SciPy fails 12 points, x times 1e-160, 1e-100, 1e100 and 1e160, where the fourth power of a "
        "step underflows or overflows (off by up to 4%, or NaN); its worst error elsewhere is 3.0e-16"
    ),
    grid_description=(
        f"{_SPLINE_CASES_TEXT}. Limits: the whole range; from 0.2 to 0.7 of the first interval; from there to 0.4 "
        "of the last interval, and back; from one data point in the middle to the next"
    ),
    grid=_cubic_spline_integral_grid,
    mpmath_fn=_mp_cubic_spline_integral,
    scipy_name="scipy.interpolate.CubicSpline.integrate",
    scipy_fn=_sc_cubic_spline_integral,
)

_PCHIP_TEXT = (
    "Monotone piecewise cubic Hermite interpolant (scipy.interpolate.PchipInterpolator) of the points (x_i, "
    "y_i): slopes from the weighted harmonic mean of the neighbouring secants (0 where they change sign or one "
    "is 0), at the ends from the three-point formula limited to keep the shape"
)
_PCHIP_CASES_TEXT = (
    "The data of cubic_spline: even and uneven steps, steps growing from 0.001 to 0.3, a narrow last step, "
    "rising, partly flat and 30-point data, 2, 3 and 4 points; the uneven 5 points with y times 1e-300, 1e-160, "
    "1e160 and 1e300, x times 1e-160, 1e-100, 1e100 and 1e160, y + 1e8 and x + 2^27; the even 5 points with x "
    "times 1e-160 and 1e160; the narrow "
    "last step with y + 1e4 and y + 1e8"
)

_PCHIP_TOLERANCE = (
    _INTERPOLATION_TOLERANCE
    + "No system is solved and no slope cancels more than its size in the scale "
    "says: a careful evaluation costs about 30 x 2^-53 of the scale, 3.4e-15; 1e-13, the usual tolerance, is above it "
    "(tested with a plain double evaluation). "
)

PCHIP = Spec(
    name="pchip",
    description=f"{_PCHIP_TEXT}. Output: its values at the points xq, all within the data",
    inputs=("x", "y", "xq"),
    scale_formulas=(("y", _PCHIP_SCALE),),
    scale_fn=_pchip_scales,
    tolerance=1e-13,
    tolerance_reason=(
        _PCHIP_TOLERANCE
        + "SciPy fails 4 points, x times 1e-160 and 1e160 (NaN); its worst error elsewhere is 1.5e-16"
    ),
    grid_description=f"{_PCHIP_CASES_TEXT}. {_INNER_TEXT}",
    grid=_pchip_grid,
    mpmath_fn=_mp_pchip,
    scipy_name="scipy.interpolate.PchipInterpolator",
    scipy_fn=_sc_pchip,
)

PCHIP_EXTRAPOLATE = Spec(
    name="pchip_extrapolate",
    description=(
        f"{_PCHIP_TEXT}. Output: its values at the points xq outside the data, where the first or "
        "last cubic goes on (SciPy's default)"
    ),
    inputs=("x", "y", "xq"),
    scale_formulas=(("y", _PCHIP_SCALE),),
    scale_fn=_pchip_scales,
    tolerance=1e-13,
    tolerance_reason=(
        _PCHIP_TOLERANCE
        + "SciPy fails 4 points, x times 1e-160 and 1e160 (NaN); its worst error elsewhere is 1.9e-16"
    ),
    grid_description=f"{_PCHIP_CASES_TEXT}. {_OUTER_TEXT}",
    grid=_pchip_extrapolate_grid,
    mpmath_fn=_mp_pchip,
    scipy_name="scipy.interpolate.PchipInterpolator",
    scipy_fn=_sc_pchip,
)

_INTERP1D_TEXT = (
    "One-dimensional interpolation (scipy.interpolate.interp1d) of the points (x_i, y_i). Input kind is a "
    "code: 0 linear, 1 nearest (halfway: the lower point), 2 nearest-up (the upper), 3 zero (the last data point at or "
    "below), 4 slinear (as linear), 5 quadratic, 6 cubic (not-a-knot), 7 previous, 8 next. The quadratic spline is "
    "SciPy's: its breaks lie halfway between the data points, none in the first and the last interval"
)
_INTERP1D_SCALE = (
    "0 for the kinds that return a data value (nearest, nearest-up, zero, previous, next): only "
    "that value passes. Linear and slinear: |y_i| + |m_i u| with the secant m_i. Cubic: as cubic_spline. "
    "Quadratic: the same for its terms c_k u^k, k = 0..2, from the nearer data point, u at least "
    "half the interval's width. Rounded up to three digits"
)
_INTERP1D_CASES_TEXT = f"Every kind on the data of pchip: {_PCHIP_CASES_TEXT}; and on 5 points in mixed order. Quadratic needs 3 points, cubic 4"

INTERP1D = Spec(
    name="interp1d",
    description=f"{_INTERP1D_TEXT}. Output: the values at the points xq, all within the data",
    inputs=("kind", "x", "y", "xq"),
    scale_formulas=(("y", _INTERP1D_SCALE),),
    scale_fn=_interp1d_scales,
    tolerance=1e-13,
    tolerance_reason=(
        _SPLINE_TOLERANCE.format(condition="33", bound="3.7e-14") + "SciPy's worst error is 5.5e-16"
    ),
    grid_description=(
        f"{_INTERP1D_CASES_TEXT}. {_INNER_TEXT}; the middle of an interval only where it is exact (else 0.45), "
        "because rounding would decide which data point is nearer"
    ),
    grid=_interp1d_grid,
    mpmath_fn=_mp_interp1d,
    scipy_name="scipy.interpolate.interp1d",
    scipy_fn=_sc_interp1d,
)

INTERP1D_EXTRAPOLATE = Spec(
    name="interp1d_extrapolate",
    description=(
        f"{_INTERP1D_TEXT}. Output: the values at the points xq outside the data with "
        "fill_value='extrapolate': the first or last piece goes on"
    ),
    inputs=("kind", "x", "y", "xq"),
    scale_formulas=(("y", _INTERP1D_SCALE),),
    scale_fn=_interp1d_scales,
    tolerance=1e-13,
    tolerance_reason=(
        _SPLINE_TOLERANCE.format(condition="33", bound="3.7e-14")
        + "SciPy fails 3 points, the cubic with y + 1e8 and, where the last step is narrow, y + 1e4 (up to 1.7e-12: its sum of B-splines cancels far outside the data); its worst error elsewhere is 6.2e-14"
    ),
    grid_description=(
        f"{_INTERP1D_CASES_TEXT}. {_OUTER_TEXT}; previous only above the data and next only below, where SciPy "
        "has a value"
    ),
    grid=_interp1d_extrapolate_grid,
    mpmath_fn=_mp_interp1d,
    scipy_name="scipy.interpolate.interp1d",
    scipy_fn=_sc_interp1d_extrapolate,
)


# --- interpolation: BPoly, CloughTocher2DInterpolator (roadmap step 4, part 108) ---
#
# BPoly is a rational function of its inputs: exact fractions again, rounded once.


def _bernstein(t, k: int, j: int):
    return math.comb(k, j) * t**j * (1 - t) ** (k - j)


def _bernstein_differences(rows: list[list], h, nu: int) -> list[list]:
    """The Bernstein coefficients of the nu-th derivative from those of a polynomial of degree
    k on an interval of width h: k! / (k - nu)! / h^nu times their nu-th differences. Each
    coefficient is a row of its parts, so that the parts stay apart."""
    k = len(rows) - 1
    for _ in range(nu):
        rows = [[b - a for a, b in zip(p, q, strict=True)] for p, q in itertools.pairwise(rows)]
    factor = Fraction(math.perm(k, nu)) / h**nu
    return [[factor * v for v in row] for row in rows]


def _bpoly_pieces(c, x) -> list[list[list[Fraction]]]:
    """Per interval the Bernstein coefficients c_j, as c_0 and the steps c_(l+1) - c_l up to j:
    a derivative then has no part of the size of c_0."""
    m = len(x) - 1
    pieces = []
    for i in range(m):
        column = c[i::m]
        steps = [b - a for a, b in itertools.pairwise(column)]
        pieces.append(
            [
                [column[0], *(s if k < j else Fraction(0) for k, s in enumerate(steps))]
                for j in range(len(column))
            ]
        )
    return pieces


def _hermite_pieces(x, y, dy, ddy) -> list[list[list[Fraction]]]:
    """Per interval the Bernstein coefficients of the polynomial with the given values, first
    and (unless ddy is empty) second derivatives at both ends, in the parts y_i, y_(i+1) - y_i
    and the derivatives' terms: p^(r)(0) = k! / (k - r)! times the r-th difference at the end."""
    pieces = []
    for i, h in enumerate(b - a for a, b in itertools.pairwise(x)):
        step, k = y[i + 1] - y[i], 5 if ddy else 3
        s, t = h * dy[i] / k, h * dy[i + 1] / k
        zero = Fraction(0)
        if ddy:
            u, v = (h * h * w / (k * (k - 1)) for w in (ddy[i], ddy[i + 1]))
            pieces.append(
                [
                    [y[i], zero, zero, zero, zero, zero],
                    [y[i], zero, s, zero, zero, zero],
                    [y[i], zero, 2 * s, u, zero, zero],
                    [y[i], step, zero, zero, -2 * t, v],
                    [y[i], step, zero, zero, -t, zero],
                    [y[i], step, zero, zero, zero, zero],
                ]
            )
        else:
            pieces.append(
                [
                    [y[i], zero, zero, zero],
                    [y[i], zero, s, zero],
                    [y[i], step, zero, -t],
                    [y[i], step, zero, zero],
                ]
            )
    return pieces


def _bernstein_values(pieces, x, xq, nu: int) -> list[mpmath.mpf]:
    out = []
    for q in xq:
        i = _piece(x, q)
        h = x[i + 1] - x[i]
        c = [sum(row) for row in _bernstein_differences(pieces[i], h, nu)]
        t, k = (q - x[i]) / h, len(c) - 1
        out.append(_mp_fraction(sum(v * _bernstein(t, k, j) for j, v in enumerate(c))))
    return out


def _bernstein_sizes(rows) -> list[mpmath.mpf]:
    return [_mp_fraction(sum(abs(v) for v in row)) for row in rows]


def _bernstein_scales(pieces, x, xq, nu: int) -> list[float]:
    """The largest size of a Bernstein coefficient of the derivative on the interval, which
    bounds it there, a size being the sum of the absolute parts; outside the data the sum of
    the sizes times the absolute Bernstein polynomials, if that is larger."""
    out = []
    for q in xq:
        i = _piece(x, q)
        h = x[i + 1] - x[i]
        sizes = _bernstein_sizes(_bernstein_differences(pieces[i], h, nu))
        t, k = _mp_fraction((q - x[i]) / h), len(sizes) - 1
        s = mpmath.fsum(v * abs(_bernstein(t, k, j)) for j, v in enumerate(sizes))
        out.append(_round_up(max(s, *sizes)))
    return out


def _mp_bpoly(c, x, xq, nu) -> list[mpmath.mpf]:
    c, x, xq = _exact(c), _exact(x), _exact(xq)
    return _bernstein_values(_bpoly_pieces(c, x), x, xq, int(nu))


def _bpoly_scales(c, x, xq, nu) -> dict:
    c, x, xq = _exact(c), _exact(x), _exact(xq)
    with mpmath.workdps(40):
        return {"y": _bernstein_scales(_bpoly_pieces(c, x), x, xq, int(nu))}


def _sc_bpoly(c, x, xq, nu) -> list[float]:
    return _sc_or_nan(lambda: sp.BPoly(np.reshape(c, (-1, len(x) - 1)), x)(xq, int(nu)), len(xq))


def _mp_bpoly_hermite(x, y, dy, ddy, xq, nu=0) -> list[mpmath.mpf]:
    x, y, dy, ddy, xq = map(_exact, (x, y, dy, ddy, xq))
    return _bernstein_values(_hermite_pieces(x, y, dy, ddy), x, xq, int(nu))


def _bpoly_hermite_scales(x, y, dy, ddy, xq, nu=0) -> dict:
    x, y, dy, ddy, xq = map(_exact, (x, y, dy, ddy, xq))
    with mpmath.workdps(40):
        return {"y": _bernstein_scales(_hermite_pieces(x, y, dy, ddy), x, xq, int(nu))}


def _sc_from_derivatives(x, y, dy, ddy) -> sp.BPoly:
    return sp.BPoly.from_derivatives(x, np.transpose([y, dy, ddy] if ddy else [y, dy]))


def _sc_bpoly_hermite(x, y, dy, ddy, xq, nu=0) -> list[float]:
    return _sc_or_nan(lambda: _sc_from_derivatives(x, y, dy, ddy)(xq, int(nu)), len(xq))


def _bernstein_primitive(c, t):
    """The integral from 0 to t: a polynomial of degree k + 1 whose Bernstein coefficients are
    the running sums of the c_j over k + 1."""
    k = len(c)
    sums = [Fraction(0), *itertools.accumulate(c)]
    return sum(v / k * _bernstein(t, k, j) for j, v in enumerate(sums))


def _mp_bpoly_hermite_integral(x, y, dy, ddy, a, b) -> list[mpmath.mpf]:
    x, y, dy, ddy = map(_exact, (x, y, dy, ddy))
    pieces = _hermite_pieces(x, y, dy, ddy)
    out = []
    for lo, hi in zip(_exact(a), _exact(b), strict=True):
        total = Fraction(0)
        for i, u, v in _integral_pieces(x, min(lo, hi), max(lo, hi)):
            h, c = x[i + 1] - x[i], [sum(row) for row in pieces[i]]
            total += h * (_bernstein_primitive(c, v / h) - _bernstein_primitive(c, u / h))
        out.append(_mp_fraction(total if lo <= hi else -total))
    return out


def _bpoly_hermite_integral_scales(x, y, dy, ddy, a, b) -> dict:
    x, y, dy, ddy = map(_exact, (x, y, dy, ddy))
    out = []
    with mpmath.workdps(40):
        pieces = _hermite_pieces(x, y, dy, ddy)
        for lo, hi in zip(_exact(a), _exact(b), strict=True):
            total = mpmath.mpf(0)
            for i, _, v in _integral_pieces(x, min(lo, hi), max(lo, hi)):
                total += _mp_fraction(v) * max(_bernstein_sizes(pieces[i]))
            out.append(_round_up(total))
    return {"y": out}


def _sc_bpoly_hermite_integral(x, y, dy, ddy, a, b) -> list[float]:
    def run():
        s = _sc_from_derivatives(x, y, dy, ddy)
        return [s.integrate(lo, hi) for lo, hi in zip(a, b, strict=True)]

    return _sc_or_nan(run, len(a))


# Clough and Tocher's interpolant (R. W. Clough, J. L. Tocher, 1965) as SciPy documents it: on
# the Delaunay triangles of the points a C1 function, cubic on each third of a triangle, whose
# gradients at the points minimise the curvature (G. M. Nielson, Math. Comp. 40, 1983; R. J.
# Renka, A. K. Cline, Rocky Mountain J. Math. 14, 1984). The triangles are found exactly, the
# gradients solve a linear system, and every length is taken between points of the data.


def _delaunay(px, py) -> list[tuple[int, int, int]]:
    """The Delaunay triangles, counterclockwise: the faces of the lower hull of the points
    lifted to x^2 + y^2, decided exactly. Where four points lie on a circle and either diagonal
    will do, a lift by an amount too small for anything else picks one."""
    n = len(px)
    span = max(max(px) - min(px), max(py) - min(py))
    tiny = span**2 / Fraction(10) ** 300
    heights = [(px[i] - px[0]) ** 2 + (py[i] - py[0]) ** 2 + tiny * (i * i % 7) for i in range(n)]
    lifted = list(zip(px, py, heights, strict=True))
    triangles = []
    for a, b, c in itertools.combinations(range(n), 3):
        u, v = (tuple(q - p for p, q in zip(lifted[a], lifted[k], strict=True)) for k in (b, c))
        area = u[0] * v[1] - u[1] * v[0]
        if area == 0:
            continue
        if area < 0:
            b, c, u, v, area = c, b, v, u, -area
        # The plane through the three lifted points, height = slope_x dx + slope_y dy.
        sx, sy = (u[2] * v[1] - u[1] * v[2]) / area, (u[0] * v[2] - u[2] * v[0]) / area
        if all(
            q[2] - lifted[a][2] > sx * (q[0] - px[a]) + sy * (q[1] - py[a])
            for k, q in enumerate(lifted)
            if k not in (a, b, c)
        ):
            triangles.append((a, b, c))
    return triangles


def _curvature_system(px, py, z, edges):
    """Rows and right-hand sides of the equations for the gradients g_i = (g_2i, g_2i+1). Along
    an edge e = p_j - p_i of length L the cubic with these end slopes has the bending energy
    int w''^2 = 4 / L^3 ((e g_i)^2 + (e g_i)(e g_j) + (e g_j)^2 - 3 D e (g_i + g_j) + 3 D^2),
    D = z_j - z_i; its sum over all edges is smallest where, for every i,
    sum_j e (2 e g_i + e g_j) / L^3 = sum_j 3 D e / L^3."""
    rows, rhs = [{} for _ in range(2 * len(px))], [[mpmath.mpf(0)] for _ in range(2 * len(px))]
    for i, j in edges:
        e = [_mp_fraction(q[j] - q[i]) for q in (px, py)]
        rise = _mp_fraction(z[j] - z[i])
        cube = mpmath.hypot(*e) ** 3
        for a, b in ((i, j), (j, i)):  # e and D change sign together
            for r in (0, 1):
                for s in (0, 1):
                    w = e[r] * e[s] / cube
                    row = rows[2 * a + r]
                    row[2 * a + s] = row.get(2 * a + s, 0) + 2 * w
                    row[2 * b + s] = row.get(2 * b + s, 0) + w
                rhs[2 * a + r][0] += 3 * rise * e[r] / cube
    return rows, rhs


def _triangle_edges(triangles) -> list[tuple[int, int]]:
    return sorted({tuple(sorted(e)) for t in triangles for e in itertools.combinations(t, 2)})


def _curvature_gradients(px, py, z, triangles) -> list[tuple[mpmath.mpf, mpmath.mpf]]:
    solution = _solve_rows(*_curvature_system(px, py, z, _triangle_edges(triangles)))
    return [(a[0], b[0]) for a, b in itertools.batched(solution, 2)]


def _barycentric(px, py, triangle, x, y) -> list[Fraction]:
    a, b, c = triangle

    def area(i, j):
        return (px[i] - x) * (py[j] - y) - (px[j] - x) * (py[i] - y)

    parts = [area(b, c), area(c, a), area(a, b)]
    return [p / sum(parts) for p in parts]


def _clough_tocher_net(px, py, z, gradients, triangles, triangle, sizes=False):
    """Bezier ordinates of the element, relative to z at the first corner: the value at Q, the
    three next to Q on the spokes, the three next to the corners on the spokes, the three
    inner ones and the six on the edges. Q is the centroid. The ordinates on the edges and next to
    the corners are fixed by z and the gradients. The derivative along an edge's far side d is
    linear between its ends, which fixes the inner ordinate m_k opposite corner k; d joins the
    two corners opposite the edge, or, on the hull, runs from the middle of the edge to the
    corner opposite. C1 across the spokes gives the rest (P. Alfeld, CAGD 1, 1984; G. Farin,
    CAGD 3, 1986). With sizes=True the sum of the absolute terms of each instead."""
    corners = [[_mp_fraction(v[k] - v[triangle[0]]) for v in (px, py)] for k in triangle]
    g = [gradients[k] for k in triangle]
    f = [_mp_fraction(z[k] - z[triangle[0]]) for k in triangle]
    if sizes:
        f = [abs(v) for v in f]

    def along(v, w):
        return mpmath.hypot(*v) * mpmath.hypot(*w) if sizes else v[0] * w[0] + v[1] * w[1]

    def times(w, v):
        return abs(w) * v if sizes else w * v

    def minus(v, w):
        return [v[0] - w[0], v[1] - w[1]]

    centre = [mpmath.fsum(p[r] for p in corners) / 3 for r in (0, 1)]
    near = [f[k] + along(g[k], minus(centre, corners[k])) / 3 for k in range(3)]
    inner, edge = [], {}
    for k in range(3):
        i, j = (k + 1) % 3, (k + 2) % 3
        e = minus(corners[j], corners[i])
        middle = [(corners[i][r] + corners[j][r]) / 2 for r in (0, 1)]
        ends = {triangle[i], triangle[j]}
        across = [t for t in triangles if ends < set(t) and t != triangle]
        if across:
            (far,) = set(across[0]) - ends
            d = [_mp_fraction(v[far] - v[triangle[k]]) for v in (px, py)]
        else:
            d = minus(corners[k], middle)
        # d = alpha (Q - middle) + tau e
        q = minus(centre, middle)
        det = q[0] * e[1] - q[1] * e[0]
        alpha = (d[0] * e[1] - d[1] * e[0]) / det
        tau = (q[0] * d[1] - q[1] * d[0]) / det
        edge[i, j] = f[i] + along(g[i], e) / 3
        edge[j, i] = f[j] + along(g[j], minus([0, 0], e)) / 3
        cross = (along(g[i], d) + along(g[j], d)) / 6
        inner.append(
            times(1 / alpha, cross)
            + times((alpha / 2 + tau) / alpha, edge[i, j])
            + times((alpha / 2 - tau) / alpha, edge[j, i])
        )
    spoke = [(inner[(k + 1) % 3] + inner[(k + 2) % 3] + near[k]) / 3 for k in range(3)]
    return f, near, inner, edge, spoke, mpmath.fsum(spoke) / 3


def _clough_tocher_places(px, py, xq, yq):
    """The triangles, and for each point the one that holds it with the point's coordinates in
    it: on an edge either one will do, because the function is continuous."""
    triangles = _delaunay(px, py)
    places = []
    for x, y in zip(xq, yq, strict=True):
        each = ((t, _barycentric(px, py, t, x, y)) for t in triangles)
        places.append(next((t, w) for t, w in each if min(w) >= 0))
    return triangles, places


def _clough_tocher_values(px, py, z, gradients, triangles, places) -> list[mpmath.mpf]:
    out = []
    for triangle, w in places:
        f, near, inner, edge, spoke, centre = _clough_tocher_net(
            px, py, z, gradients, triangles, triangle
        )
        k = min(range(3), key=lambda k: w[k])  # the point is in the third opposite corner k
        i, j = (k + 1) % 3, (k + 2) % 3
        a, b, c = (_mp_fraction(v) for v in (w[i] - w[k], w[j] - w[k], 3 * w[k]))
        value = (
            a**3 * f[i] + b**3 * f[j] + c**3 * centre
            + 3 * (a * a * b * edge[i, j] + a * b * b * edge[j, i])
            + 3 * c * (a * a * near[i] + b * b * near[j])
            + 3 * c * c * (a * spoke[i] + b * spoke[j])
            + 6 * a * b * c * inner[k]
        )  # fmt: skip
        out.append(_mp_fraction(z[triangle[0]]) + value)
    return out


def _mp_clough_tocher(px, py, z, xq, yq) -> list[mpmath.mpf]:
    px, py, z, xq, yq = map(_exact, (px, py, z, xq, yq))
    triangles, places = _clough_tocher_places(px, py, xq, yq)
    gradients = _curvature_gradients(px, py, z, triangles)
    return _clough_tocher_values(px, py, z, gradients, triangles, places)


def _clough_tocher_size(px, py, z, gradients, triangles, triangle) -> mpmath.mpf:
    """|z| at the first corner plus the largest size of an ordinate relative to it, a size
    being the sum of the absolute terms (lengths for the products of vectors)."""
    f, near, inner, edge, spoke, _ = _clough_tocher_net(
        px, py, z, gradients, triangles, triangle, sizes=True
    )
    return abs(_mp_fraction(z[triangle[0]])) + max(*f, *near, *inner, *edge.values(), *spoke)


def _clough_tocher_scales(px, py, z, xq, yq) -> dict:
    px, py, z, xq, yq = map(_exact, (px, py, z, xq, yq))
    with mpmath.workdps(40):
        triangles, places = _clough_tocher_places(px, py, xq, yq)
        data = (px, py, z, _curvature_gradients(px, py, z, triangles), triangles)
        return {"y": [_round_up(_clough_tocher_size(*data, t)) for t, _ in places]}


_GRADIENT_TOL = 1e-14


def _sc_clough_tocher(px, py, z, xq, yq) -> list[float]:
    points = np.column_stack([px, py])
    try:
        f = sp.CloughTocher2DInterpolator(points, z, tol=_GRADIENT_TOL, maxiter=100_000)
    except RuntimeError:  # Qhull found the points flat
        return [math.nan] * len(xq)
    return [float(v) for v in f(xq, yq)]


# Clouds of points on a grid of 1/64, so that they can be moved and stretched exactly; no four
# points of one lie on a circle with no other inside, or its triangles would not be the only ones.
_CLOUDS = {
    "three": ((0.0, 4.0, 1.0), (0.0, 1.0, 3.0)),
    "four": ((0.0, 4.0, 3.5, 0.5), (0.0, 0.5, 3.0, 2.5)),
    "five": ((0.0, 1.0, 0.25, 1.25, 0.625), (0.0, 0.125, 1.0, 1.125, 0.5)),  # finding 130's
    "eight": (
        (0.0, 1.5, 3.25, 0.75, 2.125, 3.5, 1.0, 2.75),
        (0.25, 0.0, 0.5, 1.625, 1.875, 2.25, 3.0, 3.375),
    ),
    "uneven": (
        (0.0, 4.0, 4.25, 0.25, 1.0, 1.125, 1.0625, 1.1875),
        (0.0, 0.25, 4.0, 3.75, 1.0, 1.0625, 1.1875, 1.25),
    ),
    "flat": (
        (0.0, 7.0, 15.0, 24.0, 32.0, 4.0, 12.0, 20.0, 29.0),
        (0.0, 0.25, 0.0625, 0.375, 0.125, 1.0, 1.25, 1.0625, 1.375),
    ),
    "twenty": (
        tuple((37 * i % 64) / 16 for i in range(20)),
        tuple((23 * i * i + 11 * i + 5) % 61 / 16 for i in range(20)),
    ),
}
_LATTICE = (
    tuple(float(i % 4) for i in range(16)),
    tuple(float(i // 4) for i in range(16)),
)


def _uneven_heights(n: int) -> tuple[float, ...]:
    return tuple(((6101 * i + 217) % 1000) / 500 - 1 for i in range(n))


def _plane(px, py) -> tuple[float, ...]:
    return tuple(5 + 2 * x - 3 * y for x, y in zip(px, py, strict=True))


_WEIGHTS = ((4, 2, 2), (1, 1, 6), (3, 4, 1), (5, 1, 2), (2, 3, 3))


def _cloud_queries(px, py) -> tuple[tuple[float, ...], tuple[float, ...]]:
    """A point in each triangle (in eight of them, spread evenly, if there are more), at
    changing places, then the middle of an edge inside and of one on the hull, and a data
    point."""
    triangles = _delaunay(_exact(px), _exact(py))
    some = triangles[:: -(-len(triangles) // 8)]
    points = [
        tuple(
            float(sum(w * Fraction(v[k]) for w, k in zip(_WEIGHTS[n % 5], t, strict=True)) / 8)
            for v in (px, py)
        )
        for n, t in enumerate(some)
    ]
    edges = [e for t in triangles for e in itertools.combinations(sorted(t), 2)]
    inner = [e for e in edges if edges.count(e) == 2]
    hull = [e for e in edges if edges.count(e) == 1]
    for i, j in (*inner[:1], *hull[:1]):
        points.append(tuple(float((Fraction(v[i]) + Fraction(v[j])) / 2) for v in (px, py)))
    points.append((px[-1], py[-1]))
    return tuple(p[0] for p in points), tuple(p[1] for p in points)


def _cloud(px, py, z, size=1.0, move=(0.0, 0.0), z_size=1.0, z_move=0.0):
    """One point of a dataset: the cloud times `size` and moved, z times z_size and moved."""
    queries = _cloud_queries(px, py)
    px, py, *queries = (
        tuple(size * v + move[axis] for v in part)
        for part, axis in ((px, 0), (py, 1), (queries[0], 0), (queries[1], 1))
    )
    return px, py, tuple(z_size * v + z_move for v in z), *queries


def _clough_tocher_grid():
    clouds = [(*c, _uneven_heights(len(c[0]))) for c in _CLOUDS.values()]
    x, y = _CLOUDS["eight"]
    bowl = tuple(a * a + a * b - b * b / 2 for a, b in zip(x, y, strict=True))
    eight = (x, y, _uneven_heights(8))
    return [
        *(_cloud(*c) for c in clouds),
        *(_cloud(*c, _plane(*c)) for c in (*_CLOUDS.values(), _LATTICE)),
        _cloud(x, y, bowl),
        *(_cloud(*eight, size=2.0**k, z_size=2.0**k) for k in (-332, -20, 20, 332)),
        *(_cloud(*eight, size=2.0**k, z_size=2.0**k) for k in (-366, -358, 340, 366)),
        *(_cloud(*eight, size=2.0**k) for k in (-332, -20)),
        *(_cloud(*eight, z_size=2.0**k) for k in (20, 332, 1000)),
        *(_cloud(*eight, z_move=v) for v in (1e4, 1e8)),
    ]


def _clough_tocher_offset_grid():
    points = []
    for name in ("five", "eight", "twenty"):
        x, y = _CLOUDS[name]
        for z in (_uneven_heights(len(x)), _plane(x, y)):
            points.extend(_cloud(x, y, z, move=(v, -v)) for v in (100.0, 1e4, 1e6, 1e8))
    x, y = _CLOUDS["eight"]
    # A survey: 200 m across, eastings and northings in metres.
    points.append(_cloud(x, y, _uneven_heights(8), size=64.0, move=(5e5, 5.4e6), z_size=100.0))
    x, y = _CLOUDS["five"]
    points.append(_cloud(x, y, _plane(x, y), size=2.0**-6, move=(1e10, -1e10)))  # finding 130's
    return points


_BPOLY_COEFFICIENTS = tuple(((3301 * i + 407) % 1000) / 250 - 2 for i in range(21))
_UNIT_INTERVAL = (0.0, 1.0)
_UNIT_POINTS = (0.5, 0.2, 0.9, 0.03, 0.65, 0.0, 1.0)


def _bpoly_grid():
    cases = [
        (_BPOLY_COEFFICIENTS[: k + 1], _UNIT_INTERVAL, _UNIT_POINTS) for k in (1, 2, 3, 5, 10, 20)
    ]
    quintic = _BPOLY_COEFFICIENTS[:6]
    cases += [(_times(quintic, s), _UNIT_INTERVAL, _UNIT_POINTS) for s in ("1e-300", "1e300")]
    cases += [(_plus(quintic, v), _UNIT_INTERVAL, _UNIT_POINTS) for v in (1e4, 1e8)]
    x = _CURVES["uneven5"][0]
    for breaks in (x, _times(x, "1e-100"), _times(x, "1e100"), _plus(x, 2.0**27)):
        points = (*_inner_points(breaks), *_outer_points(breaks))
        cases.append((_BPOLY_COEFFICIENTS[:16], breaks, points))
    return [
        # Beyond the degree a derivative is 0; of a piecewise cubic the second one jumps.
        (c, x, xq[: len(x) - 1] if nu and len(x) > 2 else xq, float(nu))
        for c, x, xq in cases
        for nu in range(min(3, len(c)))
    ]


def _derivative_data(n: int, k: int) -> tuple[float, ...]:
    return tuple(((4447 * k * i + 1231 * k) % 1000) / 200 - 2.5 for i in range(n))


def _hermite_cases():
    """(x, y, first derivatives, second derivatives, empty for the cubic): the derivatives are
    scaled with the data."""

    def both(x, y, x_size="1", y_size="1"):
        ratio = Fraction(y_size) / Fraction(x_size)
        first = _times(_derivative_data(len(x), 1), ratio)
        yield x, y, first, ()
        if x_size[-3:] != "160":  # the second derivatives are no doubles there
            yield x, y, first, _times(_derivative_data(len(x), 2), ratio / Fraction(x_size))

    for x, y in (*_CURVES.values(), _SHORT_CURVES["two"], _SHORT_CURVES["three"]):
        if len(x) <= 10:
            yield from both(x, y)
    x, y = _CURVES["uneven5"]
    for s in _CURVE_SIZES:
        yield from both(x, _times(y, s), y_size=s)
    for s in _CURVE_STEPS:
        yield from both(_times(x, s), y, x_size=s)
    x2, y2 = _CURVES["narrow"]
    for data in (
        (x, _plus(y, 1e8)),
        (_plus(x, 2.0**27), y),
        (x2, _plus(y2, 1e4)),
        (x2, _plus(y2, 1e8)),
    ):
        yield from both(*data)


def _bpoly_hermite_grid():
    return [(*case, _inner_points(case[0])) for case in _hermite_cases()]


def _bpoly_hermite_extrapolate_grid():
    return [
        (*case, _outer_points(case[0]))
        for case in _hermite_cases()
        if max(map(abs, case[1])) < 1e299  # beyond, the scale is no double far outside
    ]


def _bpoly_hermite_derivative_grid():
    # Beyond the given orders a derivative jumps at the data points.
    return [
        (*case, _inner_points(case[0], knots=nu <= (2 if case[3] else 1)), float(nu))
        for case in _hermite_cases()
        if 1e-150 < case[0][1] - case[0][0] < 1e150  # beyond, x^-3 is out of range
        for nu in (1, 2, 3)
    ]


def _bpoly_hermite_integral_grid():
    return [(*case, *_integral_limits(case[0])) for case in _hermite_cases()]


_BERNSTEIN_SCALE = (
    "largest size of a Bernstein coefficient of {what} on the interval, which bounds {what} there, a size being "
    "the sum of the absolute parts of the coefficient: {parts}{outside}. Rounded up to three digits"
)
_OUTSIDE_SCALE = "; outside the data the sum of the sizes times the absolute Bernstein polynomials, if that is larger"
_HERMITE_PARTS = (
    "y_i, y_(i+1) - y_i and the multiples of h y' and h^2 y'' at both ends (h the interval's width)"
)
_BPOLY_TOLERANCE = (
    _INTERPOLATION_TOLERANCE
    + "What rounding costs is a few units of 2^-53 of the scale for each step of de Casteljau's scheme (R. T. Farouki, V. T. Rajan, "
    "CAGD 4, 1987), and up to 31 times as much for a careful evaluation in powers of t, whose coefficients at degree 5 are up "
    "to 31 times as large in all: 31 x 20 x 2^-53 = 6.9e-14. 1e-13, the usual tolerance, is above it (tested, also with a plain double evaluation of "
    "each kind). "
)
_HERMITE_TEXT = (
    "Piecewise polynomial with given values y and first derivatives dy at the points x (cubic), and given second derivatives ddy "
    "where ddy is not empty (quintic): scipy.interpolate.BPoly.from_derivatives(x, [[y, dy], ...]) or (x, [[y, dy, ddy], ...])"
)
_HERMITE_CASES_TEXT = (
    "Each data set once cubic and once quintic. Data (n points): even steps (5 and 8), uneven steps (5 and 8), steps growing from 0.001 to 0.3 (7), "
    "a last step of 0.01 beside steps of 1 to 2 (6), rising (7), partly flat (7), 2 and 3 points; derivatives between -2.5 and 2.5. The uneven 5 points with y times 1e-300, "
    "1e-160, 1e160 and 1e300, x times 1e-160 (cubic only), 1e-100, 1e100 and 1e160 (cubic only), the derivatives scaled "
    "alike, y + 1e8 and x + 2^27; the data with the narrow last step with y + 1e4 and y + 1e8"
)
_HERMITE_INPUTS = ("x", "y", "dy", "ddy")

BPOLY = Spec(
    name="bpoly",
    description=(
        "Piecewise polynomial in the Bernstein basis (scipy.interpolate.BPoly(c, x)(xq, nu)): on [x_i, x_(i+1)], with t = (xq - x_i) / (x_(i+1) - x_i), "
        "the sum over j of c_(j,i) binom(k, j) t^j (1 - t)^(k - j), or its derivative of order nu. c is listed row by row (all "
        "intervals for j = 0, then for j = 1, ...); the degree k is its length over the number of intervals, minus 1. Outside "
        "the breakpoints x the first or last polynomial goes on"
    ),
    inputs=("c", "x", "xq", "nu"),
    scale_formulas=(
        (
            "y",
            _BERNSTEIN_SCALE.format(
                what="the derivative",
                parts="c_0 and the steps c_(j+1) - c_j, so that a derivative has no part of the size of c_0",
                outside=_OUTSIDE_SCALE,
            ),
        ),
    ),
    scale_fn=_bpoly_scales,
    tolerance=1e-13,
    tolerance_reason=(
        _INTERPOLATION_TOLERANCE
        + "What rounding costs is a few units of 2^-53 of the scale for each step of de Casteljau's scheme (R. T. Farouki, V. T. Rajan, "
        "CAGD 4, 1987), at degree 20 below 7e-15; 1e-13, the usual tolerance, is above it (tested, also with a plain "
        "double evaluation). SciPy's worst error is 5.5e-16"
    ),
    grid_description=(
        "nu = 0, 1, 2 (up to the degree). One interval [0, 1]: degrees 1, 2, 3, 5, 10 and 20 with coefficients between -2 and 2, and degree 5 with c "
        "times 1e-300 and 1e300, c + 1e4 and c + 1e8, at xq = 0.5, 0.2, 0.9, 0.03, 0.65, 0 and 1. Four uneven intervals, cubic: "
        "as they are, x times 1e-100 and 1e100, x + 2^27; for nu = 0 at a point in every interval, at the first, the middle and the last "
        "breakpoint and at 0.5, 3 and 20 widths of the end interval and half the range beyond each end, for nu = 1 and 2 at the points in the intervals"
    ),
    grid=_bpoly_grid,
    mpmath_fn=_mp_bpoly,
    scipy_name="scipy.interpolate.BPoly",
    scipy_fn=_sc_bpoly,
)

BPOLY_HERMITE = Spec(
    name="bpoly_hermite",
    description=f"{_HERMITE_TEXT}. Output: its values at the points xq, all within the data",
    inputs=(*_HERMITE_INPUTS, "xq"),
    scale_formulas=(
        (
            "y",
            _BERNSTEIN_SCALE.format(what="the polynomial", parts=_HERMITE_PARTS, outside=""),
        ),
    ),
    scale_fn=_bpoly_hermite_scales,
    tolerance=1e-13,
    tolerance_reason=_BPOLY_TOLERANCE + "SciPy's worst error is 2.7e-16",
    grid_description=f"{_HERMITE_CASES_TEXT}. {_INNER_TEXT}",
    grid=_bpoly_hermite_grid,
    mpmath_fn=_mp_bpoly_hermite,
    scipy_name="scipy.interpolate.BPoly.from_derivatives",
    scipy_fn=_sc_bpoly_hermite,
)

BPOLY_HERMITE_EXTRAPOLATE = Spec(
    name="bpoly_hermite_extrapolate",
    description=(
        f"{_HERMITE_TEXT}. Output: its values at the points xq outside the data, where the first or last polynomial goes on"
    ),
    inputs=(*_HERMITE_INPUTS, "xq"),
    scale_formulas=(
        (
            "y",
            _BERNSTEIN_SCALE.format(
                what="the polynomial", parts=_HERMITE_PARTS, outside=_OUTSIDE_SCALE
            ),
        ),
    ),
    scale_fn=_bpoly_hermite_scales,
    tolerance=1e-13,
    tolerance_reason=_BPOLY_TOLERANCE + "SciPy's worst error is 2.1e-16",
    grid_description=f"{_HERMITE_CASES_TEXT}; without y times 1e300, where the scale is no double far outside. {_OUTER_TEXT}",
    grid=_bpoly_hermite_extrapolate_grid,
    mpmath_fn=_mp_bpoly_hermite,
    scipy_name="scipy.interpolate.BPoly.from_derivatives",
    scipy_fn=_sc_bpoly_hermite,
)

BPOLY_HERMITE_DERIVATIVE = Spec(
    name="bpoly_hermite_derivative",
    description=f"{_HERMITE_TEXT}. Output: its derivative of order nu at the points xq within the data",
    inputs=(*_HERMITE_INPUTS, "xq", "nu"),
    scale_formulas=(
        (
            "y",
            _BERNSTEIN_SCALE.format(what="the derivative", parts=_HERMITE_PARTS, outside="")
            + ". y_i itself is in no coefficient of a derivative, so its distance from 0 allows nothing",
        ),
    ),
    scale_fn=_bpoly_hermite_scales,
    tolerance=1e-13,
    tolerance_reason=(
        _BPOLY_TOLERANCE
        + "SciPy fails 18 points, all those with y + 1e4 and y + 1e8 (up to 7.4e-7): it adds y to the derivatives' terms before it takes "
        "the differences; its worst error elsewhere is 1.5e-14"
    ),
    grid_description=(
        f"nu = 1, 2, 3. {_HERMITE_CASES_TEXT}; without x times 1e-160 and 1e160, where the third derivative is "
        f"no double. {_INNER_TEXT}; the data points only up to the order of the derivatives given, beyond which it jumps there"
    ),
    grid=_bpoly_hermite_derivative_grid,
    mpmath_fn=_mp_bpoly_hermite,
    scipy_name="scipy.interpolate.BPoly.from_derivatives",
    scipy_fn=_sc_bpoly_hermite,
)

BPOLY_HERMITE_INTEGRAL = Spec(
    name="bpoly_hermite_integral",
    description=f"{_HERMITE_TEXT}. Output: its integrals from a_i to b_i, limits within the data",
    inputs=(*_HERMITE_INPUTS, "a", "b"),
    scale_formulas=(
        (
            "y",
            (
                "sum over the intervals on the way of the distance from the interval's left end to the upper limit in it, times the largest "
                f"size of a Bernstein coefficient there, a size being the sum of the absolute parts of the coefficient: {_HERMITE_PARTS}. Rounded up "
                "to three digits"
            ),
        ),
    ),
    scale_fn=_bpoly_hermite_integral_scales,
    tolerance=1e-13,
    tolerance_reason=_BPOLY_TOLERANCE + "SciPy's worst error is 3.2e-16",
    grid_description=(
        f"{_HERMITE_CASES_TEXT}. Limits: the whole range, part of the first interval, from the first to the last interval, the same backwards, and from one "
        "data point to the next"
    ),
    grid=_bpoly_hermite_integral_grid,
    mpmath_fn=_mp_bpoly_hermite_integral,
    scipy_name="scipy.interpolate.BPoly.from_derivatives",
    scipy_fn=_sc_bpoly_hermite_integral,
)

_CLOUGH_TOCHER_TEXT = (
    "Clough and Tocher's interpolant through the values z at the points (px, py) (scipy.interpolate.CloughTocher2DInterpolator(points, z, tol=1e-14)), at the "
    "points (xq, yq), all inside the hull or on it. It lives on the Delaunay triangles of the points: cubic on each third of a triangle (cut at "
    "the centroid), with continuous first derivatives. Its gradients at the points are those for which the bending energy, summed over the "
    "edges of the triangles, is smallest (Nielson 1983; Renka and Cline 1984). The derivative across an edge is linear along it, in the direction from one triangle's centroid to the other's "
    "(on the hull: from the middle of the edge to the corner opposite), SciPy's choice, which the crates follow. The gradients come from an iteration that stops when a sweep changes them by less than "
    "tol, relative to their size or to 1 if they are smaller; every function is asked for tol = 1e-14. The reference is the limit, without an iteration. "
    "No rescaling of the coordinates (SciPy's default)"
)
_CLOUGH_TOCHER_SCALE = (
    "|z| at the triangle's first corner plus the largest size of a Bezier ordinate relative to it, a size being the sum of its absolute terms: "
    "differences of z, and gradients times lengths in the triangle (for the inner ordinates also the lengths' ratios). The distance of the points from 0 is in none of the "
    "terms. Rounded up to three digits"
)
_CLOUGH_TOCHER_TOLERANCE = (
    "The function depends on differences of the coordinates only, which double precision takes with one rounding each, so the distance of the points from 0 allows nothing "
    "(owner, 2026-12-24, question 7). In the long run a sweep of the iteration leaves at most 0.27 of the error on these points (tested), so what remains when it stops is at most 0.27 / 0.73 x 1e-14 of the gradients' "
    "size (or of 1): 3.7e-15 of the scale. Rounding costs about 20 x 2^-53 of it times the condition of the "
    "equations for the gradients (componentwise: Higham, Accuracy and Stability of Numerical Algorithms, section 7.2), {condition} at most on this grid, "
    "so {bound}. 1e-13, the usual tolerance, is above the sum (tested, also with a careful evaluation in double precision, iteration included). "
)
_CLOUD_TEXT = "a point in each triangle (in up to 8 of them), the middle of an edge inside and of one on the hull, and a data point"

CLOUGH_TOCHER = Spec(
    name="clough_tocher",
    description=_CLOUGH_TOCHER_TEXT,
    inputs=("px", "py", "z", "xq", "yq"),
    scale_formulas=(("y", _CLOUGH_TOCHER_SCALE),),
    scale_fn=_clough_tocher_scales,
    tolerance=1e-13,
    tolerance_reason=(
        _CLOUGH_TOCHER_TOLERANCE.format(condition="20.4", bound="4.6e-14")
        + "SciPy fails 5 points, coordinates times 2^332 and more (Qhull calls the points flat) and times 2^-358 and 2^-366 (the cube of a length underflows); its worst error elsewhere is 7.5e-16"
    ),
    grid_description=(
        "Clouds of 3, 4, 5, 8, 8 (four of them close together), 9 (32 wide, 1.4 high) and 20 points near 0, each with uneven values and with a plane 5 + 2 x - 3 y; a 4 x 4 lattice with the plane, for which "
        "the choice among its equally good triangulations does not matter (elsewhere the triangulation is the only one); a quadratic. 8 points with coordinates and values times 2^-332, 2^-20, 2^20, 2^332 (about 1e100), "
        "2^-366, 2^-358, 2^340 and 2^366 (1e110), coordinates alone times 2^-332 and 2^-20, values alone times 2^20, 2^332 and 2^1000, z + 1e4 and z + 1e8. "
        f"Points (xq, yq): {_CLOUD_TEXT}"
    ),
    grid=_clough_tocher_grid,
    mpmath_fn=_mp_clough_tocher,
    scipy_name="scipy.interpolate.CloughTocher2DInterpolator",
    scipy_fn=_sc_clough_tocher,
)

CLOUGH_TOCHER_OFFSET = Spec(
    name="clough_tocher_offset",
    description=f"{_CLOUGH_TOCHER_TEXT}. Points far from 0 compared with their distances",
    inputs=("px", "py", "z", "xq", "yq"),
    scale_formulas=(("y", _CLOUGH_TOCHER_SCALE),),
    scale_fn=_clough_tocher_scales,
    tolerance=1e-13,
    tolerance_reason=(
        _CLOUGH_TOCHER_TOLERANCE.format(condition="8.4", bound="1.9e-14")
        + "SciPy fails 7 points: moved by 1e4 to 1e8 it loses digits, and from 1e6 on Qhull can find triangles that are not Delaunay's, because it squares the coordinates as "
        "they are (then errors of up to 0.36 of the scale; a plane comes out right all the same); its worst error elsewhere is 1.6e-14"
    ),
    grid_description=(
        "The clouds of 5, 8 and 20 points of clough_tocher, with uneven values and with the plane, moved by (v, -v) with v = 100, 1e4, 1e6 and 1e8; a survey, 8 points 220 m across at easting 5e5 "
        "and northing 5.4e6 (metres); the 5 points with the plane, 1/64 in size, moved by (1e10, -1e10). "
        f"Points (xq, yq): {_CLOUD_TEXT}"
    ),
    grid=_clough_tocher_offset_grid,
    mpmath_fn=_mp_clough_tocher,
    scipy_name="scipy.interpolate.CloughTocher2DInterpolator",
    scipy_fn=_sc_clough_tocher,
)


ALL: tuple[Spec, ...] = (
    ERFCX, ERFC, ERF, ERFINV, DAWSON, FADDEEVA, FADDEEVA_HUGE, LAMBERTW0, LAMBERTWM1, LAMBERTW, GAMMA, BETA, GAMMAINC, BETAINC, BETAINC_LARGE, BETAINC_SWITCH, KV,
    YV, YV_LARGE, JV, JV_LARGE, IV, IV_LARGE, IV_NONINT,
    J0, J1, J0_LARGE, J1_LARGE, K0, FRESNEL_S, FRESNEL_C, FRESNEL_S_LARGE, FRESNEL_C_LARGE,
    BETALN, BINOM, EXPIT, LOGIT, INV_BOXCOX,
    LOGSUMEXP, COMB, FACTORIAL, XLOGY, ENTR, ELLIPK, HYP2F1, SPH_HARM_Y, JNYN_ZEROS,
    NORM_CDF, NORM_SF, NORM_PPF, NORM_ISF, NORM_PDF, NORM_LOGPDF, NORM_LOGCDF,
    T_CDF, T_SF, T_PPF, T_ISF, T_PDF, T_LOGPDF, GAMMA_CDF, GAMMA_SF, GAMMA_PPF, GAMMA_ISF, GAMMA_PDF, CHI2_PDF, CHI2_ISF,
    INVGAMMA_CDF, INVGAMMA_SF, INVGAMMA_PPF, CHI_CDF, CHI_SF, CHI_PPF, EXPON_CDF, EXPON_SF, EXPON_PPF,
    WEIBULL_CDF, WEIBULL_SF, WEIBULL_PPF, LOGNORM_CDF, LOGNORM_SF, LOGNORM_PPF,
    PARETO_CDF, PARETO_SF, PARETO_PPF,
    GUMBEL_CDF, GUMBEL_SF, GUMBEL_PPF, LAPLACE_CDF, LAPLACE_SF, LAPLACE_PPF,
    CAUCHY_CDF, CAUCHY_SF, CAUCHY_PPF, LEVY_CDF, LEVY_SF, LEVY_PPF,
    POISSON_PMF, POISSON_LOGPMF, POISSON_CDF, POISSON_SF, POISSON_PPF,
    BINOM_PMF, BINOM_LOGPMF, BINOM_CDF, BINOM_SF, BINOM_PPF, BINOM_ISF,
    GEOM_PMF, GEOM_LOGPMF, GEOM_CDF, GEOM_SF, GEOM_PPF,
    NBINOM_PMF, NBINOM_LOGPMF, NBINOM_CDF, NBINOM_SF, NBINOM_PPF,
    HYPERGEOM_PMF, HYPERGEOM_LOGPMF, HYPERGEOM_CDF, HYPERGEOM_SF, HYPERGEOM_PPF,
    RANDINT_PMF, RANDINT_LOGPMF, RANDINT_CDF, RANDINT_SF, RANDINT_PPF,
    BERNOULLI_PMF, BERNOULLI_LOGPMF, BERNOULLI_CDF, BERNOULLI_SF, BERNOULLI_PPF,
    TRIANG_CDF, TRIANG_SF, TRIANG_PPF,
    UNIFORM_CDF, UNIFORM_SF, UNIFORM_PPF,
    CATEGORICAL_PMF, CATEGORICAL_LOGPMF, CATEGORICAL_CDF, CATEGORICAL_SF, CATEGORICAL_PPF,
    DIRAC_CDF, DIRAC_SF, DIRAC_PPF,
    EMPIRICAL_CDF, EMPIRICAL_SF, EMPIRICAL_PPF,
    MULTINOMIAL_PMF, MULTINOMIAL_LOGPMF,
    BETAINCINV, BETA_CDF, BETA_SF, BETA_ISF, BETA_PDF, TTEST_1SAMP, CHISQUARE, F_ONEWAY,
    SKEWTEST, MANNWHITNEYU, FISHER_EXACT, KS_1SAMP, KS_2SAMP, ANDERSON,
    PEARSONR, PEARSONR_NEAR, SPEARMANR, KENDALLTAU,
    LINREGRESS, SKEW, SKEW_OFFSET, KURTOSIS, KURTOSIS_OFFSET, GMEAN, GMEAN_WIDE,
    CHI2_CONTINGENCY, CHI2_CONTINGENCY_NEAR, TTEST_IND, TTEST_IND_OFFSET, TTEST_IND_CONSTANT, TTEST_IND_CI, WILCOXON,
    F_CDF, F_SF, F_PPF, F_ISF, STUDENTIZED_RANGE_SF, STUDENTIZED_RANGE_PPF,
    IQR, IQR_OFFSET, MODE, NORM_MOMENT, NORM_INTERVAL, T_MOMENT, T_INTERVAL,
    MULTIVARIATE_NORMAL_LOGPDF, MULTIVARIATE_NORMAL_LOGPDF_NEAR,
    GAMMALN, GAMMASGN, GAMMAINC_LARGE, DIGAMMA, TRIGAMMA, POLYGAMMA,
    FIND_PEAKS, ARGRELMAX, GET_WINDOW, HANN, HILBERT, DETREND, PERIODOGRAM, WELCH,
    BUTTER, IIRFILTER, CHEBY2, FIRWIN, TF2ZPK, FREQZ, IIRNOTCH,
    LFILTER, LFILTER_ZI, SOSFILT, SOSFILTFILT, LFILTER_BUTTER, FILTFILT, SAVGOL_FILTER, MEDFILT,
    RESAMPLE, RESAMPLE_POLY, CONVOLVE, CORRELATE, FFTCONVOLVE,
    RANKDATA, ZSCORE, ZSCORE_OFFSET,
    LINEAR_SUM_ASSIGNMENT, LINEAR_SUM_ASSIGNMENT_COST, BOXCOX, GAUSSIAN_KDE, GAUSSIAN_KDE_OFFSET, GAUSSIAN_KDE_2D,
    QUAD, QUAD_INF, DBLQUAD,
    TRAPEZOID, SIMPSON, TRAPEZOID_FUNCTION, SIMPSON_FUNCTION,
    CUBIC_SPLINE, CUBIC_SPLINE_EXTRAPOLATE, CUBIC_SPLINE_DERIVATIVE, CUBIC_SPLINE_INTEGRAL,
    PCHIP, PCHIP_EXTRAPOLATE, INTERP1D, INTERP1D_EXTRAPOLATE,
    BPOLY, BPOLY_HERMITE, BPOLY_HERMITE_EXTRAPOLATE, BPOLY_HERMITE_DERIVATIVE, BPOLY_HERMITE_INTEGRAL,
    CLOUGH_TOCHER, CLOUGH_TOCHER_OFFSET,
)  # fmt: skip
