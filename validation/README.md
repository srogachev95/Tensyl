# Archived comparisons

The cases and committed outputs here record earlier calculations. The
Python validation library and its campaign runners have been retired.
Use the [current evidence guide](../docs/validation/index.md) for scope
and the executable checks in `tests/` for the present wall model.

The independent [stage comparison](scripts/stage_reference.py) uses
NumPy and a separately installed CalculiX binary. Pass its location
with `--ccx`. Use a new output directory for each mesh. The reference
files here are excluded from package distributions.
