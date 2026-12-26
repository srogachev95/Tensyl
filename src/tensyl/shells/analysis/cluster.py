"""Count real buckles below a prescribed load on the sharp linear cylinder."""

from dataclasses import dataclass

import numpy as np

from tensyl.shells.analysis.prestress import _bands, _spaces
from tensyl.shells.solve.spectrum import Spectrum, screen, through_gap
from tensyl.shells.system import action, families
from tensyl.shells.system.angular import Angular


@dataclass(frozen=True, slots=True)
class Group:
    """Constrained phase coefficients including one witness beyond the count."""

    space: Angular
    spectrum: Spectrum
    amplitudes: np.ndarray
    copies: int

    @property
    def count(self):
        return (len(self.spectrum.values) - 1) * self.copies


@dataclass(frozen=True, slots=True)
class Cluster:
    """The same shifts were tested on every mesh, including the last one."""

    shifts: tuple[float, ...]
    meshes: tuple[dict[int, Group], ...]

    @property
    def counts(self):
        return tuple({k: g.count for k, g in groups.items()} for groups in self.meshes)


def _upper(groups):
    """Largest upper load of a counted mode, including the inverse metric residual."""
    upper = 0.0
    for group in groups.values():
        s = group.spectrum
        if group.count:
            theta = max(s.values[:-1] + s.errors[:-1])
            if not theta < 0:
                raise ArithmeticError("A counted mode has no finite upper load.")
            upper = max(upper, -1.0 / theta)
    if not upper:
        raise ArithmeticError("The first load was missed by the inertia count.")
    return upper


def first_group(*trials, tolerance=0.001, limit=16):
    """Close the first overlapping load windows across one or more meshes.

    Each trial is a (linear state, perturbation orders) pair. Include a
    neighbor b of a counted load a when b(1-eps) <= a(1+eps). Every
    extension repeats the independent inertia test on all meshes. The
    extra eigenvector alone cannot rule out an unseen intervening mode.
    """
    if not trials or not 0 < tolerance < 1 or type(limit) is not int or limit < 1:
        raise ValueError("Supply meshes, a relative tolerance and a positive group limit.")
    trials = tuple((state, tuple(orders)) for state, orders in trials)
    first = []
    for state, orders in trials:
        interval = state.linear_buckling(orders=orders).factor_interval
        if interval is None:
            raise ArithmeticError("A first load has no direct bracket.")
        first.append(interval)
    ratio = (1 + tolerance) / (1 - tolerance)
    upper = max(b for _, b in first)
    if upper > min(a for a, _ in first) * ratio:
        raise ArithmeticError("The first load windows on these meshes do not overlap.")
    shifts = []
    previous = -1
    while True:
        shift = upper * ratio
        shifts.append(shift)
        meshes = tuple(
            at_load(state, orders, shift, extract=True, limit=limit) for state, orders in trials
        )
        largest = max(map(_upper, meshes))
        if largest <= upper:
            return Cluster(tuple(shifts), meshes)
        size = sum(g.count for groups in meshes for g in groups.values())
        if size <= previous:
            raise ArithmeticError("The load window moved without adding a mode.")
        previous = size
        upper = np.nextafter(largest, np.inf)


def _evaluate(state, zero, space, axis, factor, extract, limit):
    G, K, ties, pair = _bands(state, zero, space, axis)
    copies = 2 if pair else 1
    if ties:
        raise ValueError("Use a cylinder with two open cuts.")
    if not extract:
        return copies * screen(G, K, factor)
    spectrum = through_gap(G, K, factor, limit=limit)
    fixed, _ = families.constraints(
        state.model.base, state.case, space, omit_constant=bool(space.phase)
    )
    free = np.ones((state.model.base._mesh.size, space.width), bool)
    free.flat[fixed] = False
    amplitudes = np.zeros((len(spectrum.values), *free.shape))
    for q, v in zip(amplitudes, spectrum.vectors, strict=True):
        q[free] = pair.expand(v) if pair else v
    return Group(space, spectrum, amplitudes, copies)


def _prepared(state, orders, equilibrium_tolerance):
    """Prepare one rebalanced test field and enumerate every cyclic family."""
    orders = tuple(orders)
    model = state.model
    if state.geometry != "linear" or not model.coupled or not model.space.released:
        raise ValueError("Use the linear cylinder with independent in-plane slopes.")
    if len(orders) < 2 or orders != tuple(range(len(orders))):
        raise ValueError("Include every order from zero to the proposed cutoff.")
    if state.convergence and not state.convergence.resolved:
        raise ArithmeticError("The preload search remains unresolved.")
    spaces = _spaces(state, orders, None, recover=False)
    if spaces is None:
        raise MemoryError("The phase count requires direct bands above the storage limit.")
    zero, _, groups, axis = spaces
    if not zero.equilibrium_residual <= equilibrium_tolerance < 1:
        raise ArithmeticError("Rebalance the linear preload in the enlarged space.")
    repeat = model.repeats
    if set(groups) != set(range(1, repeat // 2 + 1)):
        raise ArithmeticError("Missing phase in the cluster search.")
    zero._action = action.prepare(
        zero._projection, zero.local, zero.args, zero._temperature, 1, geometric=True
    )

    def spaces_to_test():
        yield zero.space
        for k, group in groups.items():
            yield zero.space.extend(
                (0, *group), zero.angles * repeat, 1, cutoff=orders[-1], phase=k
            )

    return zero, spaces_to_test(), axis


def at_load(state, orders, factor, *, extract=False, limit=16, equilibrium_tolerance=1e-5):
    """Return counts or complete groups at one load on the tested finite space.

    Resolve each phase separately. No partial result survives an incomplete
    set of families, a failed preload or an ambiguous inertia count.
    """
    zero, spaces, axis = _prepared(state, orders, equilibrium_tolerance)
    return {
        space.phase: _evaluate(state, zero, space, axis, factor, extract, limit) for space in spaces
    }
