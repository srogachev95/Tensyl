"""Small self-contained study inputs packaged alongside the solver."""

from importlib.resources import files

EXAMPLES = (
    "tank",
    "bend",
    "section",
    "cap",
    "lands",
    "hydrostatic",
    "stage",
    "sleeve",
    "patterned",
    "interstage",
    "taper",
)


def example(name: str = "tank") -> str:
    """Return an editable YAML study. No network or checkout is needed."""
    if name not in EXAMPLES:
        raise ValueError(f"Choose an example from {EXAMPLES}.")
    return files("tensyl.study").joinpath("examples", f"{name}.yaml").read_text(encoding="utf-8")
