"""Signed loss intervals in load factor or path distance."""

from tensyl.core._validation import positive_number
from tensyl.shells.drawing.loads import Case, ConvergenceError


def bisect(left, right, trial, resolved, *, iterations=128):
    """Keep a stable and a nonpositive endpoint, without inferring signs from failures.

    A trial evaluates every requested family. On rejection the path
    controller can reduce its step or switch to an arc predictor.
    """
    for _ in range(iterations):
        if resolved(left, right):
            return left, right
        point, failed = trial(left, right)
        if failed:
            right = point
        else:
            left = point
    raise ArithmeticError("Could not refine the first event.")


def combine(preload: Case, increment: Case, factor: float) -> Case:
    return Case(
        name=f"{increment.name} @ {factor:.12g}",
        pressure=preload.pressure + factor * increment.pressure,
        pressure_gradient=preload.pressure_gradient + factor * increment.pressure_gradient,
        axial_force=preload.axial_force + factor * increment.axial_force,
        extension=preload.extension + factor * increment.extension,
        delta_temperature=preload.delta_temperature + factor * increment.delta_temperature,
        caps=preload.caps or increment.caps,
    )


def bracket(test, max_factor, intervals, rtol, *, start=0.0):
    """Advance monotonically until a signed loss, then bisect from the stable side."""
    limit = positive_number(max_factor, name="max_factor")
    tolerance = positive_number(rtol, name="rtol")
    if tolerance >= 1.0 or tolerance < 1.0e-10:
        raise ValueError("Choose 1e-10 <= rtol < 1 for a resolved factor bracket.")
    if isinstance(intervals, bool) or not isinstance(intervals, int) or intervals < 1:
        raise ValueError("intervals must be a positive integer.")
    rejected = []
    lo = start
    positive, failed = test(lo, None)
    if failed:
        raise ValueError("Preload already has a nonpositive tangent.")

    def advance(target):
        # A large trial can jump past a bifurcation into a region where
        # Newton stalls. Reduce that step without assigning it a sign.
        trial = target
        while True:
            try:
                tangent, bad = test(trial, positive.solution)
                return trial, tangent, bad
            except ConvergenceError as exc:
                rejected.append((trial, str(exc)))
                if trial - lo <= max(1.0e-12 * limit, tolerance * trial / 8):
                    raise ConvergenceError(
                        f"Cannot resolve equilibrium beyond factor {lo:g}. "
                        f"No instability inferred from the rejected step at {trial:g}. {exc}"
                    ) from exc
                trial = lo + (trial - lo) / 2

    for step in range(1, intervals + 1):
        target = limit if step == intervals else start + (limit - start) * (step / intervals)
        while lo < target:
            hi, negative, failed = advance(target)
            if failed:
                break
            lo, positive = hi, negative
        if failed:
            break
    else:
        return lo, None, positive, None, (), tuple(rejected)

    def midpoint(a, b):
        nonlocal positive, lo
        lo, positive, _ = a
        mid = lo + (b[0] - lo) / 2
        if mid in (lo, b[0]):
            raise ArithmeticError("Load bracket cannot be refined in double precision.")
        point = advance(mid)
        return point, point[2]

    (lo, positive, _), (hi, negative, failed) = bisect(
        (lo, positive, ()),
        (hi, negative, failed),
        midpoint,
        lambda a, b: b[0] - a[0] <= tolerance * b[0],
    )
    return lo, hi, positive, negative, failed, tuple(rejected)
