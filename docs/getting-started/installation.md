# Installation

## Run the Fourier solver

The shell model and drawing API require the development checkout.
Use Python 3.12 or later. From the root directory run

```bash
uv sync --locked --extra solver
uv run --locked --extra solver python docs/examples/scripts/tank.py
```

In an existing Python environment, install the working tree with
`python -m pip install -e '.[solver]'`. The [tank walkthrough](first-tank.md)
explains the output. The base dependencies suffice for the section
calculator. The solver extra adds Numba, SciPy and Polars. Importing
Tensyl leaves the numerical solver unloaded. On the first solve,
Numba compiles the kernels for the argument types in use. See
[design sweeps](../user-guide/design-sweeps.md) for cache location
and worker count. Only the separate test group uses JAX.

On Apple Silicon the solver extra requests NumPy 2.3.5 or later. With
NumPy 2.0.2 on the test Mac, matrix products in the joint transformation
and in SciPy emitted divide, overflow and invalid warnings even for the
packaged tank. The reported bracket and mode agreed with the locked build.
Changing only NumPy to 2.3.5 eliminated the warnings across 63 installed
wheel tests with runtime warnings raised as errors. Keep numerical
warnings enabled when investigating other hardware or designs.

## Published section tools

To use the published section tools with Python 3.12 or later, run

```bash
uv add tensyl
```

Or use pip in an active environment:

```bash
python -m pip install tensyl
```

Check the version with `python -c "import tensyl; print(tensyl.__version__)"`.

The redesign examples require a checkout of this branch. To install the
0.4.0 release for the earlier workflows, use
`python -m pip install tensyl==0.4.0`. When updating from 0.3.1, see the
[migration notes](https://github.com/srogachev95/Tensyl/blob/v0.4.0/CHANGELOG.md#updating-from-031).

<span id="working-on-the-redesign"></span>

## From Source

Clone the release source to run the complete example scripts:

```bash
git clone --branch v0.4.0 https://github.com/srogachev95/Tensyl.git
cd Tensyl
uv sync --group dev
uv run python docs/examples/scripts/walkthrough.py
```

## Unit Policy

Use one consistent unit system. This handbook uses metres, newtons, kilograms,
and kelvins for temperature differences. Tensyl works with numerical values;
[unit labels](../user-guide/units-and-consistency.md) describe the chosen system.

## Verification Commands

Contributor setup and checks live in
[CONTRIBUTING.md](https://github.com/srogachev95/Tensyl/blob/main/CONTRIBUTING.md).

Next try the [tank](first-tank.md) or [plain skin](first-abd-stiffness.md).
