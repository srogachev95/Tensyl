"""Abaqus conventional-shell general section keyword output."""

from __future__ import annotations

import re

from tensyl.wall import Section


def _name(value: str) -> str:
    if re.fullmatch(r"[A-Za-z][A-Za-z0-9_]{0,79}", value) is None:
        msg = (
            "Abaqus name must start with a letter and contain 1–80 letters, digits, or underscores."
        )
        raise ValueError(msg)
    return value


def abaqus_shell_general_section(
    stiffness: Section,
    *,
    elset: str,
    orientation: str | None = None,
    explicit: bool = False,
) -> str:
    """Return full ABD and transverse-shear keyword data in consistent units.

    The caller must align Abaqus section axes and normal with the wall axes
    and place the shell at the stiffness reference surface. No offset, rotation,
    unit conversion, or material definition is added.

    Args:
        stiffness: Local stiffness with engineering shear and twist components.
        elset: Existing element-set name (letters, digits, underscores).
        orientation: Existing orientation name, if the default axes do not match.
        explicit: Require positive known surface mass for Abaqus/Explicit.

    Returns:
        Keyword fragment ending in a newline. Density is mass per surface area.

    Raises:
        ValueError: If names are invalid, shear stiffness is not positive
            definite, or Explicit has no positive areal mass.
    """
    keyword = f"*SHELL GENERAL SECTION, ELSET={_name(elset)}"
    if orientation is not None:
        keyword += f", ORIENTATION={_name(orientation)}"
    if stiffness.shape:
        raise ValueError("Choose a scalar wall.")
    mass = stiffness.areal_mass
    if explicit and (mass is None or mass <= 0):
        msg = "Abaqus/Explicit requires a positive known areal_mass."
        raise ValueError(msg)
    if mass is not None:
        keyword += f", DENSITY={mass:.17g}"
    if stiffness.shear is None:
        raise ValueError("Abaqus export requires both transverse shear stiffnesses.")
    packed = [f"{stiffness.abd[row, col]:.17g}" for row in range(6) for col in range(row + 1)]
    lines = [
        "** Tensyl: align section axes/normal and reference surface with the supplied stiffness.",
        keyword,
        *(", ".join(packed[start : start + 8]) for start in range(0, 21, 8)),
        "*TRANSVERSE SHEAR STIFFNESS",
        ", ".join(f"{value:.17g}" for value in (*stiffness.shear, 0.0)),
    ]
    return "\n".join(lines) + "\n"
