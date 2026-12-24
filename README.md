<img src="docs/assets/brand/tensyl-logo.jpeg" alt="Tensyl logo" width="245">

# Tensyl

**Preliminary strength and buckling of shells of revolution in Python.**

Draw the meridian and the walls. Tensyl turns each wall into a smeared
elastic section, solves the joined shell with geometric nonlinearity,
and recovers nominal stresses in the skin, plies and ribs. The same
equilibrium supplies the tangent for a Fourier buckling search. You
can stop at the section stiffness or take the model through a design sweep.

[Start with a tank](docs/getting-started/first-tank.md) ·
[Engineering handbook](docs/index.md) · [Evidence](docs/validation/index.md) ·
[Development plan](REDESIGN.md) · [Enriched Fourier verification](ENRICHED-FOURIER.md#implementation-and-verification-record)

## Run the development version

The Fourier solver is on this branch. The published 0.4.0 package contains
the earlier section tools. In this checkout with Python 3.12 or later, run

```bash
uv sync --locked --extra solver
uv run --locked --extra solver python docs/examples/scripts/tank.py
```

To inspect or edit the same drawing without writing Python, run

```bash
uv run --locked --extra solver tensyl example tank > tank.yaml
uv run --locked --extra solver tensyl run tank.yaml --html tank.html --format text
```

Open `tank.html` to [inspect the shape, stress and mode](docs/user-guide/inspection.md).
The [study format](docs/user-guide/studies.md) supports strict inputs,
selected jobs, JSON results and batches. You can [save one design](docs/user-guide/studies.md#save-one-design) from a Python model or a sweep.

## Test a stage or an isolated component

Use the [stage guide](docs/user-guide/stage.md) to define shared domes,
pressure boundaries, sleeves and unpressurized hardware. Inspect reactions
and nominal member stresses at an operating case, then vary one action
from an unloaded or preloaded equilibrium. The [worked comparison](docs/validation/stage.md)
shows the isolated dome, two installed conditions and an axial barrel test.

```bash
uv run --locked --extra solver tensyl example stage > stage.yaml
uv run --locked --extra solver tensyl run stage.yaml --html stage.html --format text
uv run --locked --extra solver tensyl example sleeve | uv run --locked --extra solver tensyl run - --format text
```

### Put the seams and the load path on the same drawing

The `patterned` example places six weld lands on the lower barrel,
attaches the skirt through four pads and loads a single arc of the top
ring. The two liquid inventories share a dome. Inspect the pressure
difference, support reaction and nominal stresses across the weld edges.

```bash
uv run --locked --extra solver tensyl example patterned > patterned.yaml
uv run --locked --extra solver tensyl run patterned.yaml --html patterned.html --format text
```

The example fixes the angular orders for replay. Remove `stage.orders`
to [choose harmonics automatically](docs/user-guide/studies.md#control-angular-accuracy).
Read the [force, motion and work checks](docs/validation/stage.md#two-partially-filled-tanks-with-a-common-dome)
before using a result in sizing. For a separate cylinder comparison, run
`tensyl example lands` and see the [NASA benchmarks](docs/validation/orthogrid-cylinders.md#twelve-comparisons-at-48-elements).

## One vessel, two load cases

Use metres, newtons, kilograms and pascals throughout this example.
The heads and barrel meet at the skin midplane. Positive pressure acts
outward. The external-pressure search starts from zero.

```python
import tensyl as ts

metal = ts.IsotropicMaterial(E=70e9, nu=0.33, density=2700)
skin = ts.prepare(ts.Skin(thickness=0.003, material=metal))
grid = ts.prepare(
    ts.Orthogrid(
        skin_thickness=0.002,
        total_height=0.027,
        side="inward",
        stringers=ts.Ribs(width=0.002, pitch=0.100),
        rings=ts.Ribs(width=0.002, pitch=0.150),
        material=metal,
    )
)


def head(end):
    return ts.Shell(
        surface=ts.EllipsoidalHead(radius=1.5, depth=1.5, end=end),
        section=skin,
        elements=40,
        cluster="end" if end == "start" else "start",
    )


tank = ts.Assembly(
    {
        "aft": head("start"),
        "barrel": ts.Shell(
            surface=ts.Cylinder(1.5, 4.0), section=grid, elements=80, cluster="both"
        ),
        "forward": head("end"),
    }
).prepare()

fill = tank.solve(ts.Case(name="fill", pressure=80000))
center = fill.at("barrel", u=0.5)
tip = center.recover().axial_stress(member="stringer", fiber="inward")
print("Hoop force per length", center.membrane_force[1])
print("Stringer tip stress", tip)
peaks = fill.strength()
print("Peak sampled von Mises stress", peaks.filter(quantity="von_mises")["value"].max())

vacuum = ts.Case(name="external", pressure=-80000)
limit = tank.buckling(vacuum, orders=range(81), tolerance=1e-8)
print(limit.status, limit.factor, limit.order, limit.max_residual)
for mode in limit.modes:
    barrel = mode.resolution()[1]
    print(barrel.part, barrel.participation, barrel.findings)
```

Under 80 kPa internal pressure, expect about **120.15 kN/m** of hoop
force at midspan and **10.08 MPa** at the inward stringer tip.
On the external path, the first observed loss occurs at about **44.31 kPa**
in order **5**. The mode is concentrated in the barrel. Check the reported
spacing and wavelength findings before using the smeared result.

These are ideal elastic calculations for preliminary design. A nominal
rib stress does not resolve a fillet. A Fourier mode does not check pocket
buckling or crippling. Use detailed analysis for short waves, load
introduction and local failure. Apply project-specific knockdowns and
allowables in the sizing application.

## Go further

| Engineering question | Entry point |
|---|---|
| How does a full tank load a support ring? | [Axial pressure gradient](docs/user-guide/equilibrium.md#load-a-full-tank-with-a-pressure-gradient) |
| What happens under bending, shear or torque? | [Coupled Fourier equilibrium and stability](docs/user-guide/coupled.md) |
| Where is the critical skin or rib stress? | [One-sided recovery and envelopes](docs/user-guide/strength.md) |
| Are the grid and mesh fine enough? | [Mode wavelength and strain variation](docs/user-guide/resolution.md) |
| Is the weld load still changing? | [Edge functions and per-reading convergence](docs/user-guide/lands.md#resolve-a-bonded-edge) |
| Can I select the lightest design yet? | [Progressive refinement and design ranking](docs/user-guide/design-sweeps.md#refine-a-shortlist) |
| Which wall changes save mass? | [Joined tank sizing](docs/user-guide/sizing.md), [design populations](docs/user-guide/design-sweeps.md) and [sensitivities](docs/user-guide/sensitivity.md) |
| What equations and checks support the result? | [Shell energy](docs/theory/shell-energy.md) and [buckling evidence](docs/user-guide/stability.md) |

## Standalone section calculator

`grid.A`, `grid.B`, `grid.D` and `grid.As` in the tank example are
available with the base installation. Prepare a drawing, any supported
grid cell or an imported section without loading the numerical solver.
For a plain 2 mm aluminum sheet you can also use the low-level plate law.

```python
from tensyl import IsotropicMaterial, isotropic_plate

aluminum = IsotropicMaterial(E=70e9, nu=0.33, density=2700)
skin_thickness = 0.002
skin = isotropic_plate(aluminum, thickness=skin_thickness)
```

The skin has `A11 = 157.109 MN/m`, `D11 = 52.3697 N m` and mass
`5.4 kg/m²`. Follow the [section walkthrough](docs/getting-started/first-homogenized-cell.md)
or explore the [rib patterns](docs/user-guide/rib-patterns.md).

[Contributing](CONTRIBUTING.md) · [Changelog](CHANGELOG.md) · [MIT license](LICENSE)
