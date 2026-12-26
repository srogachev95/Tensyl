"""How much could a shared in-plane slope move the outward comparison?

Use the nominal drawings in NASA/TM-2010-216876, sections 2 and 6.
Keep the two regional polynomial degrees and quadrature fixed within
each pair. The shared slope is a sensitivity test. The report does
not identify the displacement interpolation at the bond.
"""

from dataclasses import asdict, dataclass

import numpy as np

from .cylinder import Cylinder
from .outward import REFERENCE, changed
from .study import SIDES, Case, Space, emit, solve


@dataclass(frozen=True)
class Joined(Space):
    """Omit the two land-only slope columns while retaining the common tangent."""

    @property
    def release(self):
        return False


def _stress(state):
    zero = state.families[0]
    return zero.barrel.stress(state.q, zero.phi, zero.theta)


def compare(case, degrees):
    """Swap the two equilibrated prestresses before repeating all four searches."""
    if case != Case(case.side, elements=case.elements):
        raise ValueError("Use the nominal Design 1 drawing.")
    cylinder = Cylinder(case)
    split, joined = [
        solve(cylinder, kind("split", degrees=degrees), jets=True) for kind in (Space, Joined)
    ]
    for a, b in zip(split.families, joined.families, strict=True):
        if not (
            a.width == b.width + 2
            and np.array_equal(a.theta, b.theta)
            and np.array_equal(a.weights, b.weights)
        ):
            raise ArithmeticError("The two bond tests need the same angular rule.")
    constrained = changed(joined, _stress(split))
    unrestricted = changed(split, _stress(joined))
    # With either common stress field, the joined trial space lies inside
    # the split space. Compare each phase even when the first one changes.
    for smaller, larger in (
        (constrained, split.metrics),
        (joined.metrics, unrestricted),
    ):
        if np.any(np.array(smaller["families"]) < np.array(larger["families"]) * (1 - 1e-7)):
            raise ArithmeticError("Adding an in-plane slope increased a fixed-stress minimum.")
    for original, other in ((split.metrics, unrestricted), (joined.metrics, constrained)):
        if not (
            original["balance"] <= 1e-7
            and abs(original["reaction_kip"] - 1000) <= 0.001
            and original["eigen_residual"] <= 1e-7
            and other["residual"] <= 1e-7
            and other["kip"] <= other["fixed_kip"] * (1 + 1e-7)
        ):
            raise ArithmeticError("Unresolved equilibrium or mode in the slope comparison.")
    return dict(
        **asdict(case),
        degrees=degrees,
        source_kip=REFERENCE[case.side],
        split=split.metrics,
        joined=joined.metrics,
        joined_with_split_stress=constrained,
        split_with_joined_stress=unrestricted,
    )


if __name__ == "__main__":
    for side in SIDES:
        for degrees in ((4, 10), (6, 14), (8, 20), (10, 28), (12, 36)):
            case = Case(side, elements=48)
            try:
                emit(**compare(case, degrees))
            except (ArithmeticError, ValueError, np.linalg.LinAlgError) as exc:
                emit(**asdict(case), degrees=degrees, status="unresolved", diagnostic=str(exc))
