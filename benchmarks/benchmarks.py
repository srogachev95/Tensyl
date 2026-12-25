from __future__ import annotations

import numpy as np

from tensyl import (
    BeamSection,
    EnergyHomogenizer,
    IsotropicMaterial,
    StiffenerFamily,
    isotropic_plate,
    orthogrid_cell,
    stiffener_family_cell,
)
from tensyl.io import from_json, from_yaml, to_json, to_yaml


def _skin():
    return isotropic_plate(IsotropicMaterial(E=70.0e9, nu=0.33), thickness=0.004)


def _section():
    return BeamSection(
        EA=1.2e6,
        EIy=50.0,
        EIz=30.0,
        GJ=20.0,
        kGAy=4.0e5,
        kGAz=3.0e5,
    )


def _orthogrid():
    section = _section()
    return orthogrid_cell(
        skin=_skin(),
        e1_section=section,
        e2_section=section,
        e1_pitch=0.40,
        e2_pitch=0.25,
        e1_axial_eccentricity=0.012,
        e2_axial_eccentricity=0.009,
    )


class HomogenizationSuite:
    def setup(self) -> None:
        self.skin = _skin()
        self.section = _section()
        self.cell = _orthogrid()
        self.families = (
            StiffenerFamily(
                section=self.section,
                spacing=0.25,
                angle_rad=0.0,
                axial_eccentricity=0.012,
                label="e1",
            ),
            StiffenerFamily(
                section=self.section,
                spacing=0.40,
                angle_rad=np.pi / 2.0,
                axial_eccentricity=0.009,
                label="e2",
            ),
        )
        self.family_cell = stiffener_family_cell(skin=self.skin, families=self.families)
        self.energy = EnergyHomogenizer()

    def time_energy_orthogrid(self) -> None:
        self.energy.compute(self.cell)

    def time_energy_stiffener_families(self) -> None:
        self.energy.compute(self.family_cell)


class SerializationSuite:
    def setup(self) -> None:
        self.result = EnergyHomogenizer().compute(_orthogrid())
        self.yaml_text = to_yaml(self.result)
        self.json_text = to_json(self.result)

    def time_to_yaml_homogenization_result(self) -> None:
        to_yaml(self.result)

    def time_from_yaml_homogenization_result(self) -> None:
        from_yaml(self.yaml_text)

    def time_to_json_homogenization_result(self) -> None:
        to_json(self.result)

    def time_from_json_homogenization_result(self) -> None:
        from_json(self.json_text)
