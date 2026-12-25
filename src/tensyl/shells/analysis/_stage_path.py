"""Load stepping, bordered continuation and event verification on shell graphs."""

from __future__ import annotations

import numpy as np
from scipy import linalg
from scipy.sparse import bmat, csc_matrix

from tensyl.shells.analysis._spectrum import Spectrum, static_candidates
from tensyl.shells.analysis.capability import Capability, Path, Point
from tensyl.shells.drawing.fluids import InventoryError
from tensyl.shells.drawing.loads import ConvergenceError
from tensyl.shells.results.evidence import Evidence, Status
from tensyl.shells.system._fourier import orders_tuple
from tensyl.shells.system._spans import full_solve, reduce_field, symmetric


class Branch:
    """Use a plane normal to the last secant and a pivoted sparse border.

    As in continuation._border, the extra equation stays active at a fold.
    Graph tangents have no single chain band. The factor column is exact
    because each allowed increment is affine in the load at fixed motion.
    """

    def __init__(self, path):
        self.path = path
        model = path.model
        case, _ = path.at(0.0)
        planar, self.fill = model.boundary.prepare(case)
        self.T, _ = model.coordinates.restriction(model.space.constraints, planar)
        self.size = None

    def vector(self, p):
        return np.r_[reduce_field(self.T, p.state.q.ravel()), p.factor]

    def step(self, a, b, ratio):
        model = self.path.model
        x, y = self.vector(a), self.vector(b)
        delta = y - x
        T = self.T
        if self.size is None:
            self.size = max(np.linalg.norm(delta[:-1]) / max(abs(delta[-1]), 1e-10), 1e-12)
        weight = np.r_[np.full(len(delta) - 1, 1 / self.size**2), 1.0]
        length = np.sqrt(delta @ (weight * delta))
        if not length > 0:
            raise ConvergenceError("Zero arc length.")
        normal = weight * delta / length
        target = y + ratio * delta
        z = target.copy()
        for i in range(18):
            q = (T @ z[:-1]).reshape(-1, model.width)
            case, loads = self.path.at(z[-1])
            e = model._evaluate(q, case, model._applied(case, loads), fill=self.fill)
            r = T.T @ e.residual
            err = np.linalg.norm(r) / max(
                np.linalg.norm(e.work.force), np.linalg.norm(e.applied), 1e-8
            )
            plane = normal @ (z - target)
            if err < 1e-9 and abs(plane) < 1e-10:
                return float(z[-1]), model.solution_type(
                    model, case, loads, "nonlinear", q, i, float(err), None, evaluation=e
                )
            c, other = self.path.at(z[-1] + 1.0)
            f = model._evaluate(q, c, model._applied(c, other), fill=self.fill)
            column = T.T @ (f.residual - e.residual)
            B = bmat(
                [
                    [T.T @ e.tangent @ T, csc_matrix(column[:, None])],
                    [csc_matrix(normal[None, :-1]), csc_matrix(normal[None, -1:])],
                ],
                format="csc",
            )
            z -= full_solve(B, np.r_[r, plane])
        raise ConvergenceError("Arc corrector failed.")


def _linearization(path, base):
    """Reference spectrum and centered changes along the equilibrated test direction."""
    from dataclasses import replace

    zero = Spectrum(base)
    origin = zero.block(0)
    T = origin.T
    model = base.model

    def trial(factor, q):
        case, loads = path.at(factor)
        e = model._evaluate(q, case, model._applied(case, loads))
        return replace(base, case=case, loads=loads, q=q, evaluation=e)

    force = base.evaluation.residual - trial(1.0, base.q).evaluation.residual
    direction = (T @ full_solve(origin.K, T.T @ force)).reshape(base.q.shape)

    def pair(h):
        return (
            Spectrum(trial(h, base.q + h * direction)),
            Spectrum(trial(-h, base.q - h * direction)),
        )

    return zero, pair


def _linear(path, base, orders, result):
    """Tangent derivative along the equilibrated path, with fixed preloads.

    Central differences at two spacings check convergence of the predicted
    multiplier. A pressure stiffness is retained at the reference equilibrium.
    """
    from dataclasses import replace

    zero, pair = _linearization(path, base)
    candidates = []
    previous = {}
    for h in (1e-3, 5e-4):
        plus, minus = pair(h)
        for n in orders:
            block = zero.block(n)
            A = block.K
            B = (minus.block(n).K - plus.block(n).K) / (2 * h)
            if not symmetric(A) or not symmetric(B, 1e-7):
                raise ArithmeticError("Linear prediction needs a symmetric stiffness pencil.")
            k = A.shape[0] - 1
            if k < 480:
                vals, vecs = linalg.eigh(
                    B.toarray(), A.toarray(), subset_by_index=(max(0, k - 1), k)
                )
            else:
                # A is the verified positive preload tangent. Request the
                # largest two multipliers without materializing a dense pencil.
                from scipy.sparse.linalg import ArpackNoConvergence, eigsh

                try:
                    vals, vecs = eigsh(
                        B,
                        k=2,
                        M=A,
                        which="LA",
                        tol=1e-10,
                        v0=np.random.default_rng(7321).standard_normal(k + 1),
                    )
                except ArpackNoConvergence as exc:
                    raise ArithmeticError("Unresolved sparse stiffness pencil.") from exc
            value = float(vals[-1])
            if value <= 0:
                continue
            factor = 1.0 / value
            if h == 1e-3:
                previous[n] = factor
            elif factor <= 1:
                if n not in previous or abs(factor - previous[n]) > 1e-3 * factor:
                    raise ArithmeticError("Unresolved incremental stiffness.")
                mode = block.mode(pencil=A - factor * B, vector=vecs[:, -1])
                if len(vals) > 1 and vals[0] >= value * (1 - 1.0e-5):
                    mode = replace(mode, clustered=True)
                if mode.residual > 1e-6:
                    raise ArithmeticError("Unresolved eigenvalue estimate.")
                candidates.append((factor, mode))
    if candidates:
        best = min(f for f, _ in candidates)
        result.prediction = best * path.scale
        result.modes = tuple(m for f, m in candidates if f <= (1 + 1e-5) * best)
        result.status = Status.LINEAR_ESTIMATE
    else:
        result.status = Status.NO_ESTIMATE
        result.diagnostic = "No positive predicted multiplier through the requested test bound."


def _static_check(state, block, mode):
    """Check singular motion directly with the real, two-phase residual."""
    model = state.model
    v = block.T @ mode.right
    if mode.order:
        model = model.fourier((0, mode.order))
        q = np.zeros((model.coordinates.size, 3))
        q[:, 0] = state.q[:, 0]
        d = np.column_stack([np.zeros(len(v)), v.real, -v.imag])
    else:
        q = state.q
        d = v.real.reshape(q.shape)
    case = state.case
    loads = model._applied(case, state.loads)
    T, _ = model.coordinates.restriction(model.space.constraints, model.boundary.check(case))

    def evaluate(q):
        return model._evaluate(q, case, loads)

    K = T.T @ evaluate(q).tangent @ T
    x = reduce_field(T, d.ravel())
    diag = np.sqrt(np.maximum(abs(K.diagonal()), 1e-24))
    h = 2e-7 / max(abs(x))
    diff = T.T @ (evaluate(q + h * d).residual - evaluate(q - h * d).residual) / (2 * h)
    if np.linalg.norm(diff / diag) > 1e-5 * np.linalg.norm(diag * x):
        raise ArithmeticError("Unresolved static divergence in full residual perturbation.")


def _verify(result, a, b, *, fold=False):
    old = Spectrum(a.state)
    new = Spectrum(b.state)
    modes = []
    static = False
    for n in b.losses:
        A = old.block(n)
        B = new.block(n)
        mode = B.mode(A)
        if not symmetric(B.K):
            static = True
            _static_check(b.state, B, mode)
        if max(mode.residual, mode.left_residual) > 1e-6 or mode.work[0] * mode.work[1] > 0:
            raise ArithmeticError("Unresolved null vector or work crossing.")
        modes.append(mode)
    if not modes:
        raise ArithmeticError("No resolved instability at the turning point.")
    for point in (a, b):
        state = point.state
        scale = max(
            np.linalg.norm(state.evaluation.applied),
            np.linalg.norm(state.evaluation.work.force),
            1e-10,
        )
        if any(
            np.linalg.norm(state.connection(k).balance()) > 1e-7 * scale
            for k in state.model.layout.rings
        ):
            raise ArithmeticError("Unbalanced ring reaction at candidate event.")
    result.last_stable = a
    result.event = b
    result.modes = tuple(modes)
    result.status = (
        Status.STATIC_DIVERGENCE
        if static
        else (Status.TURNING_POINT if fold else Status.INSTABILITY)
    )


def search(
    model,
    test,
    *,
    orders,
    preload=None,
    preload_loads=(),
    steps=8,
    tolerance=1e-5,
    method="nonlinear",
    continuation=0,
    required=None,
    audit=None,
):
    """Search to factor one. Subdivide every requested interval once for screening."""
    if (
        method not in ("linear", "nonlinear")
        or type(steps) is not int
        or steps < 1
        or not 0 < tolerance < 1
    ):
        raise ValueError("Choose linear or nonlinear, positive steps and 0 < tolerance < 1.")
    if type(continuation) is not int or continuation < 0 or (method == "linear" and continuation):
        raise ValueError("Use a nonnegative continuation step count on a nonlinear test.")
    requested = tuple(sorted(set(orders_tuple(orders)) | {0}))
    preload_loads = tuple(preload_loads)
    asymmetric = any(
        getattr(a, "pattern", None) or getattr(a, "order", 0) for a in (*preload_loads, test)
    )
    if model.width > 1 or model.patterned or asymmetric:
        if len(requested) == 1:
            raise ValueError("Include positive orders for a patterned or asymmetric stage.")
        if not set(model.orders) <= set(requested):
            raise ValueError("Include every equilibrium harmonic in the stability check.")
        if model.orders != requested:
            # Re-equilibrate the enlarged space. Retaining a narrower equilibrium
            # without its residual in the added harmonics would miss forcing.
            model = model.fourier(requested)
        scan = (0,)
    else:
        scan = requested
    path = Path(model, test, preload, preload_loads)
    from tensyl.shells.analysis.capability import progress

    target = progress(required, path.scale)
    limit = target if audit and not continuation and method == "nonlinear" else 1.0
    result = Capability(test, method, requested, fixture=path.fixture, required=required)
    failures = (ConvergenceError, ArithmeticError, np.linalg.LinAlgError)
    previous_blocks = {}

    def inspect(factor, state, *, selected=scan, advance=False):
        if audit and result.event is None:
            audit(factor, state)
        spectrum = Spectrum(state)
        for finding in state.findings:
            if finding not in result.findings:
                result.findings.append(finding)
        losses = []
        candidates = []
        for n in selected:
            block = spectrum.block(n)
            if not symmetric(block.K) and "static_only" not in result.findings:
                result.findings.append("static_only")
            if not block.positive():
                losses.append(n)
            if advance and result.event is None and block.K.shape[0] <= 256:
                if n in previous_blocks and n not in losses and not symmetric(block.K):
                    last, old = previous_blocks[n]
                    for candidate in static_candidates(old, block.K):
                        candidates.append(dict(order=n, interval=[last, factor], **candidate))
                previous_blocks[n] = (factor, block.K)
        result.history.append(
            Evidence(
                factor=factor,
                load=factor * path.scale,
                iterations=state.iterations,
                residual=state.residual,
                orders=list(selected),
                losses=losses,
                static_candidates=candidates,
            )
        )
        return Point(factor, factor * path.scale, state, tuple(losses))

    def bracket(branch, a, b, arc=False):
        for _ in range(46):
            width = abs(a.factor - b.factor)
            if width <= min(tolerance, 1e-6) * max(abs(b.factor), 1e-12) and (
                not arc
                or np.linalg.norm(b.state.q - a.state.q)
                <= 1e-6 * max(np.linalg.norm(b.state.q), 1e-10)
            ):
                break
            if arc:
                f, state = branch.step(a, b, -0.5)
            else:
                f = (a.factor + b.factor) / 2
                try:
                    state = path.solve(f, a.state)
                except ConvergenceError as exc:
                    # The high-load solution may lie on another branch.
                    # Return to the last stable secant. A failed Newton
                    # step supplies neither a negative mode nor a bound.
                    result.rejected.append((f, str(exc)))
                    return False
            # A mode can restabilize before the upper sample, or Newton
            # can switch branches. Never prune the other orders here.
            mid = inspect(f, state)
            if mid.losses:
                b = mid
            else:
                a = mid
        else:
            raise ArithmeticError("Could not refine the first event.")
        # Recheck all orders including those that were positive at the upper sample.
        low = inspect(a.factor, a.state)
        high = inspect(b.factor, b.state)
        if low.losses:
            raise ArithmeticError("Earlier loss detected in refinement. Reduce step size.")
        _verify(result, low, high, fold=arc and 0 in high.losses)
        return True

    def run(branch):
        start = inspect(0.0, path.solve(0.0), advance=True)
        if start.losses:
            result.status = Status.UNSTABLE_PRELOAD
            result.diagnostic = f"Preload is unstable or singular in {start.losses}."
            return
        result.last_stable = start
        if method == "linear":
            _linear(path, start.state, scan, result)
            return
        a = None
        b = start
        step = min(1 / (steps * 2), limit / 2)
        remaining = continuation
        arc = False
        interrupted = False
        for _ in range(steps * 8 + continuation + 80):
            if result.event is None and b.factor >= limit * (1.0 - 1e-13):
                if interrupted:
                    raise ConvergenceError("A rejected event bracket remains unverified.")
                result.status = Status.TESTED_BOUND
                return
            if result.event is not None:
                if remaining <= 0:
                    return
                remaining -= 1
                arc = True
            ratio = 1.0
            for attempt in range(18):
                try:
                    if arc and a is not None:
                        f, s = branch.step(a, b, ratio)
                        if result.event is None and f > limit:
                            f = limit
                            s = path.solve(f, b.state)
                    else:
                        f = limit if b.factor + step >= limit * (1.0 - 1.0e-13) else b.factor + step
                        s = path.solve(f, b.state)
                    break
                except failures as exc:
                    result.rejected.append((b.factor, str(exc)))
                    if arc:
                        ratio *= 0.5
                    else:
                        step *= 0.5
                        if a is not None and attempt >= 1:
                            arc = True
                            ratio = 0.5
            else:
                raise ConvergenceError("Load and arc refinements exhausted.")
            c = inspect(f, s, advance=True)
            if not c.losses and result.history[-1]["static_candidates"]:
                if "paired_static_candidate" not in result.findings:
                    result.findings.append("paired_static_candidate")
                if arc or step < 1e-7:
                    raise ArithmeticError("Repeated static candidate needs a resolved bracket.")
                # A chord can cut across a curved, nonsingular path. Rebuild
                # both halves before accepting the interval or a signed bound.
                previous_blocks.clear()
                inspect(b.factor, b.state, advance=True)
                step *= 0.5
                continue
            if a is not None and (c.factor - b.factor) * (b.factor - a.factor) < 0:
                turn = b
                # A secant bracket is well conditioned in path distance even
                # when the load derivative vanishes.
                left, right = a, c
                for _ in range(20):
                    f1, s1 = branch.step(left, turn, -0.5)
                    f2, s2 = branch.step(turn, right, -0.5)
                    u = Point(f1, f1 * path.scale, s1, ())
                    v = Point(f2, f2 * path.scale, s2, ())
                    sign = np.sign(b.factor - a.factor)
                    if sign * (u.factor - turn.factor) > 0:
                        right, turn = turn, u
                    elif sign * (v.factor - turn.factor) > 0:
                        left, turn = turn, v
                    else:
                        left, right = u, v
                    if abs(left.factor - right.factor) < 1e-9 and np.linalg.norm(
                        right.state.q - left.state.q
                    ) < 1e-4 * np.linalg.norm(turn.state.q):
                        break
                result.turns.append(inspect(turn.factor, turn.state))
                if result.event is None and not c.losses:
                    raise ArithmeticError("Turning point has no verified stability crossing.")
            if result.event is None:
                if c.losses:
                    if not bracket(branch, b, c, arc):
                        interrupted = True
                        step *= 0.5
                        if step < 1.0e-12:
                            raise ConvergenceError("Event subdivision exhausted.")
                        continue
                else:
                    result.last_stable = c
            elif set(c.losses) != set(b.losses):
                result.later.append(c)
            a, b = b, c
        raise ConvergenceError("Search step budget exhausted.")

    try:
        run(Branch(path))
    except (*failures, InventoryError) as exc:
        result.diagnostic = str(exc)
        if result.event is None:
            result.status = (
                Status.INVALID_INVENTORY if isinstance(exc, InventoryError) else Status.UNRESOLVED
            )
        else:
            result.findings.append("continuation_incomplete")
    if any(m.order == max(requested) for m in result.modes):
        result.findings.append("order_at_search_boundary")
    if any(m.clustered for m in result.modes):
        result.findings.append("unresolved_mode_cluster")
    if any(
        len(m.orders) > 1
        and np.linalg.norm(m.amplitude[:, len(m.orders) - 1]) > 1.0e-3 * np.linalg.norm(m.amplitude)
        for m in result.modes
    ):
        result.findings.append("coupled_basis_edge")
    if len(result.modes) > 1:
        result.findings.append("tied_orders")
    return result
