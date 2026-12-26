"""Reserve new drawings without solving them or looking at any reference answers.

Use the packaged study inputs in this revision. The archive records the
seed and a digest of each canonical JSON input. A changed template or
different generator needs a new reservation before tuning the selector.
"""

import hashlib
import json
from copy import deepcopy
from random import Random

from tensyl import study

SEED = 20261225


def barrel(data, rng, i):
    """Inches and lbf. Retain the compression pair and the two cut restraints."""
    data["jobs"].pop("service")
    strip = data["parts"][0]["regions"]["land"]
    stock = data["walls"]["sheet"]
    gauge = rng.uniform(0.16, 0.41)
    strip["width"] = rng.uniform(1.2, 7.9)
    stock["layers"][0]["thickness"] = gauge
    stock["offset"] = (gauge - 0.1) * rng.uniform(-0.5, 0.5)
    if i == 0:
        stock = deepcopy(data["walls"]["grid"])
        stock["layers"][-1]["thickness"] *= 1.0001
        data["walls"]["sheet"] = stock
    elif i == 1:
        strip["width"] = rng.uniform(0.45, 0.7)
    elif i == 2:
        stock["offset"] = (gauge - 0.1) / 2
    elif i == 3:
        strip.update(start=0.43, end=0.56)
    elif i in (4, 5):
        # Opposite offsets and wide stock near the observed competing
        # families. The location of a crossing is a result to be tested.
        strip["width"] = rng.uniform(7.7, 8.4)
        stock["layers"][0]["thickness"] = rng.uniform(0.17, 0.19)
        stock["offset"] = (stock["layers"][0]["thickness"] - 0.1) / 2


def taper(data, rng, i):
    """SI. Keep the radii of mating cuts and the two prescribed temperatures."""
    parts = data["parts"]
    parts["aft"]["surface"]["depth"] = rng.uniform(0.45, 0.85)
    parts["adapter"]["surface"]["length"] = rng.uniform(0.25, 0.7)
    parts["lid"]["surface"]["depth"] = rng.uniform(0.21, 0.39)
    data["cases"]["firing"]["actions"]["engine"] = rng.uniform(0.75, 1.15)


def joint(data, rng, i):
    """SI. Move the heat and mechanical contact arcs together under an eccentric load."""
    angle = rng.uniform(-0.1, 0.9)
    span = rng.uniform(0.72, 1.48)
    weld = data["rings"]["mount"]["attachments"]["skirt.end"]["weld"]
    pad = data["thermal_joints"]["contact"]["arcs"]["pad"]
    for arc in (weld, pad):
        arc.update(angle=angle, span=span)
    data["cases"]["biased"]["actions"]["eccentric"] = rng.uniform(0.3, 1.35)


def drawings():
    rng = Random(SEED)
    for example, change in [("lands", barrel), ("taper", taper), ("interstage", joint)]:
        template = study.parse(study.example(example))
        for i in range(10):
            data = template.model_dump(mode="json", exclude_unset=True)
            data["id"] = f"{example}-{i + 1:02d}"
            change(data, rng, i)
            yield type(template).model_validate(data)


def manifest():
    for drawing in drawings():
        data = drawing.model_dump(mode="json", exclude_unset=True)
        canonical = json.dumps(data, sort_keys=True, separators=(",", ":"), allow_nan=False)
        yield dict(
            seed=SEED, name=data["id"], sha256=hashlib.sha256(canonical.encode()).hexdigest()
        )


if __name__ == "__main__":
    for row in manifest():
        print(json.dumps(row))
