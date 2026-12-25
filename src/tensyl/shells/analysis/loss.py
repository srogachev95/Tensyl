"""Signed loss intervals in load factor or path distance."""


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
