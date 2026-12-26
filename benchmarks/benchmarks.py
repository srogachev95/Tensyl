"""Time a fresh wall calculation and a scalar file round trip."""

import tensyl as ts
from tensyl.io import from_json, from_yaml, to_json, to_yaml


def _orthogrid():
    return ts.orthogrid(
        skin=0.004,
        total_height=0.029,
        material=ts.IsotropicMaterial(70e9, 0.33),
        side="outward",
        stringers=ts.Rib(0.002, 0.25),
        rings=ts.Rib(0.002, 0.4),
    )


class WallSuite:
    def time_orthogrid(self):
        return _orthogrid().abd


class SerializationSuite:
    def setup(self) -> None:
        self.result = _orthogrid()
        self.yaml_text = to_yaml(self.result)
        self.json_text = to_json(self.result)

    def time_to_yaml_wall(self) -> None:
        to_yaml(self.result)

    def time_from_yaml_wall(self) -> None:
        from_yaml(self.yaml_text)

    def time_to_json_wall(self) -> None:
        to_json(self.result)

    def time_from_json_wall(self) -> None:
        from_json(self.json_text)
