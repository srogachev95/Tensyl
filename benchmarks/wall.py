"""Time one million complete section matrices, excluding drawing and validation."""

from time import perf_counter

import numpy as np

from tensyl import IsotropicMaterial
from tensyl.wall import Rib, orthogrid


def measure():
    rng = np.random.default_rng(0)
    height = rng.uniform(0.3, 0.7, 10**6)
    width = rng.uniform(0.05, 0.12, 10**6)
    elapsed = []
    for _ in range(5):
        walls = orthogrid(
            skin=0.1,
            total_height=height + 0.1,
            stringers=Rib(width, 4),
            rings=Rib(0.12, 6),
            material=IsotropicMaterial(1e7, 0.33),
            side="outward",
        )
        start = perf_counter()
        matrices = walls.abd
        elapsed.append(perf_counter() - start)
        assert matrices.shape == (10**6, 6, 6)
        np.testing.assert_allclose(matrices[-1], walls.take(-1).abd)
        del matrices, walls
    print(
        f"Million ABD matrices in seconds, best {min(elapsed):.4f}, median {np.median(elapsed):.4f}"
    )


if __name__ == "__main__":
    measure()
