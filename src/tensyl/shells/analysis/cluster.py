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


def at_load(state, orders, factor, *, extract=False, limit=16, equilibrium_tolerance=1e-5):
    """Return counts or complete groups at one load on the tested finite space.

    Resolve each phase separately. No partial result survives an incomplete
    set of families, a failed preload or an ambiguous inertia count.
    """
    orders = tuple(orders)
    model = state.model
    if state.geometry != "linear" or not model.coupled or not model.space.released:
        raise ValueError("Use the linear cylinder with independent in-plane slopes.")
    if len(orders) < 2 or orders != tuple(range(len(orders))):
        raise ValueError("Include every order from zero to the proposed cutoff.")
    if state.convergence and not state.convergence.resolved:
        raise ArithmeticError("The preload search remains unresolved.")
    spaces = _spaces(state, orders, None)
    if spaces is None:
        raise MemoryError("The phase count requires direct bands above the storage limit.")
    zero, full, groups, axis = spaces
    if not zero.equilibrium_residual <= equilibrium_tolerance < 1:
        raise ArithmeticError("Rebalance the linear preload in the enlarged space.")
    repeat = model.repeats
    if set(groups) != set(range(1, repeat // 2 + 1)):
        raise ArithmeticError("Missing phase in the cluster search.")
    zero._action = action.prepare(
        zero._projection, zero.local, zero.args, zero._temperature, 1, geometric=True
    )
    result = {0: _evaluate(state, zero, zero.space, axis, factor, extract, limit)}
    for k, group in groups.items():
        space = zero.space.extend((0, *group), zero.angles * repeat, 1, cutoff=full.cutoff, phase=k)
        result[k] = _evaluate(state, zero, space, axis, factor, extract, limit)
    return result
