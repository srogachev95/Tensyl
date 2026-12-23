"""Controlled loads and restraints on a chain of shells."""

from __future__ import annotations

from dataclasses import dataclass

from tensyl.core._validation import finite_number


@dataclass(frozen=True, slots=True, kw_only=True)
class Edge:
    """Restrain selected components at an open circular edge.

    Each True holds that displacement at zero. Rotation holds the outward
    component of the meridional displacement slope. Tangential extension
    of the wall remains free at a clamped edge. Omit restraints at a pole.
    """

    axial: bool = False
    radial: bool = False
    circumferential: bool = False
    rotation: bool = False

    def __post_init__(self) -> None:
        for name in ("axial", "radial", "circumferential", "rotation"):
            if not isinstance(getattr(self, name), bool):
                raise TypeError(f"Edge {name} is a True/False restraint.")

    @classmethod
    def clamped(cls) -> Edge:
        """Fix all translations and wall rotation."""
        return cls(axial=True, radial=True, circumferential=True, rotation=True)


@dataclass(frozen=True, slots=True, kw_only=True)
class Case:
    """One axisymmetric load state on the shell reference surface.

    Pressure is internal minus external. Explicit caps on cut ends supply
    pressure thrust. axial_force is an additional balanced pair of total
    axial loads, positive in tension. extension is the imposed axial motion
    of a restrained end relative to a restrained start, positive for growth.
    delta_temperature is a uniform change over the entire assembly.
    """

    name: str
    pressure: float = 0.0
    caps: bool = False
    axial_force: float = 0.0
    extension: float = 0.0
    delta_temperature: float = 0.0

    def __post_init__(self) -> None:
        if not isinstance(self.name, str) or not self.name.strip():
            raise ValueError("A case needs a nonempty name.")
        if not isinstance(self.caps, bool):
            raise TypeError("caps must be True or False.")
        for key in ("pressure", "axial_force", "extension", "delta_temperature"):
            object.__setattr__(self, key, finite_number(getattr(self, key), name=key))
        if self.extension and self.axial_force:
            raise ValueError("Choose axial_force or extension. They control the same motion.")


class ConvergenceError(RuntimeError):
    """A failed numerical equilibrium solve. No buckling conclusion follows."""
