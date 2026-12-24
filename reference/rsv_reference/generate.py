"""Evaluate every point of a Spec and write its JSON Lines data file."""

import json
import math
import os
import platform
import warnings
from dataclasses import dataclass
from pathlib import Path

import mpmath
import numpy as np
import scipy

from . import NUMPY_DISABLED_TARGETS, OPENBLAS_CORETYPE
from .exact import json_number, to_f64
from .spec import OVERFLOW, POLE, PRECISIONS, UNSTABLE, Spec


def check_numpy_dispatch() -> None:
    """Fail if NumPy runs AVX-512 code or OpenBLAS is not pinned (see the
    package's notes).

    NumPy reads NPY_DISABLE_CPU_FEATURES only when it is first imported, so
    an earlier import (for example by a test runner) defeats the pin.
    """
    from numpy._core._multiarray_umath import __cpu_features__

    active = [t for t in NUMPY_DISABLED_TARGETS.split() if __cpu_features__.get(t)]
    if active:
        raise RuntimeError(
            f"NumPy AVX-512 targets active ({', '.join(active)}): reference values would "
            "depend on the CPU. Import rsv_reference before numpy."
        )
    if os.environ.get("OPENBLAS_CORETYPE") != OPENBLAS_CORETYPE:
        raise RuntimeError(
            f"OPENBLAS_CORETYPE is not {OPENBLAS_CORETYPE}: reference values would depend on "
            "the CPU. Import rsv_reference before numpy and scipy."
        )


SCHEMA = 1


@dataclass(frozen=True)
class Summary:
    """Counts printed after generating one dataset."""

    name: str
    points: int
    tags: dict[str, int]


Arg = float | tuple[float, ...]


def _mp_arg(a: Arg) -> mpmath.mpf | list[mpmath.mpf]:
    return [mpmath.mpf(v) for v in a] if isinstance(a, tuple) else mpmath.mpf(a)


def _outputs(spec: Spec, value) -> tuple:
    """The function's value as a tuple with one entry per output."""
    if len(spec.outputs) == 1:
        return (value,)
    value = tuple(value)
    if len(value) != len(spec.outputs):
        raise ValueError(f"{spec.name}: {len(value)} outputs, expected {len(spec.outputs)}")
    return value


def _same(a: float, b: float) -> bool:
    return a == b or (math.isnan(a) and math.isnan(b))


def mpmath_value(spec: Spec, args: tuple[Arg, ...]) -> tuple[tuple[tuple[float, ...], ...], bool]:
    """Evaluate at every precision in PRECISIONS (inputs are exact doubles).

    Returns the correctly rounded doubles (a tuple per output: one value for a
    scalar output, one per element for an array output, the real and
    imaginary parts in turn for a complex output) and whether all precisions
    agree on every output.
    """
    arrays = spec.array_outputs()

    def doubles(name: str, v) -> tuple[float, ...]:
        if name in spec.complex_outputs:
            return tuple(
                to_f64(part) for e in v for part in (mpmath.mpc(e).real, mpmath.mpc(e).imag)
            )
        if name in arrays:
            return tuple(to_f64(mpmath.mpf(e)) for e in v)
        return (to_f64(v),)

    values = []
    for dps in PRECISIONS:
        with mpmath.workdps(dps):
            out = _outputs(spec, spec.mpmath_fn(*[_mp_arg(a) for a in args]))
            values.append(
                tuple(doubles(name, v) for name, v in zip(spec.outputs, out, strict=True))
            )
    first = values[0]
    stable = all(
        len(a) == len(b) and all(_same(x, y) for x, y in zip(a, b, strict=True))
        for v in values
        for a, b in zip(v, first, strict=True)
    )
    return first, stable


def scipy_value(
    spec: Spec, args: tuple[Arg, ...], undefined: bool = False
) -> tuple[tuple[float, ...], ...]:
    """SciPy's value. At an undefined (pole) point of an array dataset, a
    ValueError from SciPy is recorded as the undefined value: no elements for
    an array output, NaN for a scalar one."""
    arrays = spec.array_outputs()
    with np.errstate(all="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sci_args = [list(a) if isinstance(a, tuple) else a for a in args]
        try:
            out = _outputs(spec, spec.scipy_fn(*sci_args))
        except ValueError:
            if not (undefined and arrays):
                raise
            return tuple(() if o in arrays else (math.nan,) for o in spec.outputs)
        return tuple(
            tuple(p for e in v for p in (complex(e).real, complex(e).imag))
            if name in spec.complex_outputs
            else tuple(float(e) for e in v)
            if name in arrays
            else (float(v),)
            for name, v in zip(spec.outputs, out, strict=True)
        )


def header(spec: Spec, count: int) -> dict:
    py = platform.python_version_tuple()
    head = {
        "schema": SCHEMA,
        "function": spec.name,
        "description": spec.description,
        "inputs": list(spec.inputs),
        "outputs": list(spec.outputs),
        "points": count,
        "tolerance": {"rel": spec.tolerance, "reason": spec.tolerance_reason},
        "grid": spec.grid_description,
        "mpmath": {"version": mpmath.__version__, "dps": list(PRECISIONS)},
        "scipy": {"version": scipy.__version__, "function": spec.scipy_name},
        "numpy": np.__version__,
        "python": f"{py[0]}.{py[1]}",
    }
    # Array datasets only, so scalar datasets keep their headers unchanged.
    if spec.exact_outputs:
        head["exact"] = list(spec.exact_outputs)
    if spec.scale_formulas:
        head["scale"] = dict(spec.scale_formulas)
    if spec.complex_outputs:
        head["complex"] = list(spec.complex_outputs)
    if spec.unordered_outputs:
        head["unordered"] = list(spec.unordered_outputs)
    return head


def _json_list(a: Arg) -> list:
    return [json_number(v) for v in a] if isinstance(a, tuple) else [json_number(a)]


def record(spec: Spec, args: tuple[Arg, ...]) -> dict:
    tags = list(spec.input_tags(*args))
    arrays = spec.array_outputs()
    pole = POLE in tags
    if pole:
        # The whole point is undefined: an array output has no elements, or NaN
        # for each where its length is known, and a scalar output is NaN
        # (docs/conventions.md, arrays, shared rule 3).
        n = spec.undefined_length(*args) if spec.undefined_length else 0
        exact = tuple((math.nan,) * (n if o in arrays else 1) for o in spec.outputs)
    else:
        exact, stable = mpmath_value(spec, args)
        if not stable:
            tags.append(UNSTABLE)
        if any(math.isinf(v) for out in exact for v in out):
            tags.append(OVERFLOW)
    if any(math.isnan(v) for out in exact for v in out) and not tags:
        raise ValueError(f"{spec.name}{args}: mpmath gave NaN at an untagged point")
    scipy_out = scipy_value(spec, args, undefined=pole)
    rec = {
        "in": {name: _json_list(a) for name, a in zip(spec.inputs, args, strict=True)},
        "mpmath": {
            o: [json_number(v) for v in out] for o, out in zip(spec.outputs, exact, strict=True)
        },
        "scipy": {
            o: [json_number(v) for v in out] for o, out in zip(spec.outputs, scipy_out, strict=True)
        },
    }
    if spec.scale_fn is not None:
        rec["scale"] = (
            {name: [0.0] * n for name, _ in spec.scale_formulas}
            if pole
            else scales(spec, args, exact)
        )
    if tags:
        rec["tags"] = sorted(tags)
    return rec


def scales(spec: Spec, args: tuple[Arg, ...], exact: tuple[tuple[float, ...], ...]) -> dict:
    """Rule C's scale s_i for every element of every scaled output, checked to
    have one finite, non-negative value per element of the mpmath output (per
    complex element: half the stored parts)."""
    got = spec.scale_fn(*args)
    names = [name for name, _ in spec.scale_formulas]
    if sorted(got) != sorted(names):
        raise ValueError(f"{spec.name}{args}: scales for {sorted(got)}, expected {names}")
    out = {}
    for name in names:
        values = [float(v) for v in got[name]]
        n = len(exact[spec.outputs.index(name)])
        if name in spec.complex_outputs:
            n //= 2
        if len(values) != n or not all(math.isfinite(v) and v >= 0 for v in values):
            raise ValueError(f"{spec.name}{args}: bad scale for {name}: {values} ({n} elements)")
        out[name] = [json_number(v) for v in values]
    return out


def generate(spec: Spec, data_dir: Path) -> Summary:
    grid = list(spec.grid())
    records = [record(spec, args) for args in grid]
    lines = [header(spec, len(records)), *records]
    text = "".join(json.dumps(line, separators=(",", ":")) + "\n" for line in lines)
    (data_dir / f"{spec.name}.jsonl").write_text(text)
    tags: dict[str, int] = {}
    for rec in records:
        for tag in rec.get("tags", []):
            tags[tag] = tags.get(tag, 0) + 1
    return Summary(spec.name, len(records), tags)
