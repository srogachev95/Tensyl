# Work with a stage

A common dome belongs to two pressure boundaries and one structure. Name each
part once. Attach a specific end of the part to a ring. All ends on the ring
meet at one axial station. The pole of an aft-facing dome is its start. Its
rim is its end. The shell itself can extend into the previous barrel's axial
range.

```python
import tensyl as ts

metal = ts.IsotropicMaterial(E=70e9, nu=0.3, density=2700)
skin = ts.prepare(ts.Skin(thickness=0.01, material=metal))
def shell(surface):
    return ts.Shell(surface=surface, section=skin, elements=12)

head = shell(ts.EllipsoidalHead(radius=1, depth=0.5, end="start"))
front = shell(ts.EllipsoidalHead(radius=1, depth=0.5, end="end"))
barrel = shell(ts.Cylinder(1, 2))
stage = ts.Assembly(
    {"aft": head, "first": barrel, "dome": head, "second": barrel, "front": front},
    rings={
        "mount": ts.Ring("aft.end", "first.start"),
        "common": ts.Ring("first.end", "dome.end", "second.start"),
        "top": ts.Ring("second.end", "front.start"),
    },
    cavities={
        "aft": ts.Cavity("aft", "first", "dome"),
        "forward": ts.Cavity("dome", "second", "front"),
    },
)
print(stage.layout.faces, stage.layout.volumes)
dome = stage.isolate("dome")
print(dome.layout.cuts)
```

The aft volume is 2π m³. The dome displaces the same volume as the aft
head adds. The forward volume is 8π/3 m³. Pressure on the common dome is
positive from the forward tank and negative from the aft tank. The cavity
traversal chooses signs to give positive enclosed volume. Check clearances
on the actual drawing. A closed traversal alone cannot exclude self-intersection.

Isolating the dome retains the name `common` as an exposed cut. A contiguous
slice such as `stage.isolate("first", elements=slice(2, 6))` retains the
physical profile over those four elements. New cuts have the names
`first.start` and `first.end`. The selection has its own axial origin.
An open cavity has no inherited pressure. Supply the test conditions explicitly.
