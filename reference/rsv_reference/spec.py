"""Description of one reference dataset (one mathematical function)."""

from collections.abc import Callable, Sequence
from dataclasses import dataclass, field

import mpmath

# Tags are assigned only by rules in this package, never by hand.
POLE = "pole"  # the function has a pole or is undefined at this input
OVERFLOW = "overflow"  # the true value is finite but exceeds the largest double
UNSTABLE = "unstable-reference"  # mpmath gave different doubles at 50 and 100 digits
# An exact index output (a peak position) rests on a comparison of a computed
# quantity with a threshold, and that quantity lies within rounding of it, so
# double precision cannot decide the comparison (docs/conventions.md, arrays).
NEAR_THRESHOLD = "near-threshold"

PRECISIONS = (50, 100)  # decimal digits; both must round to the same double


@dataclass(frozen=True)
class Spec:
    """A function y = f(inputs) with its references and test grid.

    Inputs are scalars, or vectors (a grid tuple's element is then a tuple of
    floats, e.g. a sample for a hypothesis test). With one output (the
    default "y") mpmath_fn and scipy_fn return a number; with several they
    return a tuple, in the order of `outputs`.

    Array outputs (rule C in docs/conventions.md) are the outputs named in
    `exact_outputs` (index outputs, compared exactly) or in `scale_formulas`
    (numbers judged element by element against T max(|r_i|, s_i)); for them
    mpmath_fn and scipy_fn return a sequence, and scale_fn(*inputs) returns
    {output: [s_i, ...]} with one scale per element. Every other output is a
    scalar.

    A scaled output named in `complex_outputs` holds complex elements: its
    mpmath_fn and scipy_fn return a sequence of complex numbers, the data
    file stores each element as its real and imaginary parts in turn, and
    scale_fn gives one scale per complex element (judged by the modulus,
    rule C's shared rule 2).

    A complex output named in `unordered_outputs` is a set (roots): the crate's
    elements are paired with the reference's before judging (shared rule 8);
    mpmath_fn and scale_fn list the elements and their scales in one order.
    """

    name: str
    description: str
    inputs: tuple[str, ...]
    tolerance: float
    tolerance_reason: str
    grid_description: str
    grid: Callable[[], Sequence[tuple[float, ...]]]
    mpmath_fn: Callable[..., mpmath.mpf]
    scipy_name: str
    scipy_fn: Callable[..., float]
    # Input-based tag rules, e.g. "x is a non-positive integer" -> POLE.
    # Points tagged POLE are not evaluated with mpmath.
    input_tags: Callable[..., list[str]] = field(default=lambda *args: [])
    outputs: tuple[str, ...] = ("y",)
    exact_outputs: tuple[str, ...] = ()
    # (output, how its scale s_i is computed), written into the header.
    scale_formulas: tuple[tuple[str, str], ...] = ()
    scale_fn: Callable[..., dict[str, list[float]]] | None = None
    complex_outputs: tuple[str, ...] = ()
    # Complex outputs whose elements form a set (the roots of a polynomial):
    # judged after pairing the crate's elements with the reference's (rule C's
    # shared rule 8), so their order carries no meaning.
    unordered_outputs: tuple[str, ...] = ()
    # At a point tagged POLE an array output normally has no elements. Where the
    # result's length is known although every element is undefined (0 / 0), this
    # gives that length, and each element is recorded as NaN (shared rule 3).
    undefined_length: Callable[..., int] | None = None

    def __post_init__(self) -> None:
        scaled = {name for name, _ in self.scale_formulas}
        if not set(self.complex_outputs) <= scaled:
            raise ValueError(f"{self.name}: complex outputs must be scaled array outputs")
        if not set(self.unordered_outputs) <= set(self.complex_outputs):
            raise ValueError(f"{self.name}: unordered outputs must be complex outputs")

    def array_outputs(self) -> set[str]:
        """The outputs that are arrays: exact ones and scaled ones."""
        return set(self.exact_outputs) | {name for name, _ in self.scale_formulas}
