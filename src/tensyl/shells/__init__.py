"""Shell drawings and lazy solver types."""

from importlib import import_module
from typing import TYPE_CHECKING

from tensyl.shells.assembly import Assembly, Shell

if TYPE_CHECKING:
    from tensyl.shells.model import Model
    from tensyl.shells.results.solution import ShellState
    from tensyl.shells.solution import Solution

__all__ = ["Assembly", "Model", "Shell", "ShellState", "Solution"]


def __getattr__(name: str):
    if name not in __all__:
        raise AttributeError(name)
    module = "results.solution" if name == "ShellState" else name.lower()
    value = getattr(import_module(f"tensyl.shells.{module}"), name)
    globals()[name] = value
    return value
