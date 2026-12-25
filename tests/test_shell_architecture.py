"""Ratchet architectural debt. Runtime imports include imports inside functions."""

import ast
import json
import subprocess
from collections import defaultdict
from importlib.util import resolve_name
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SHELLS = ROOT / "src/tensyl/shells"
LEDGER = ROOT / "tests/data/shell-debt.txt"
LAYERS = ("drawing", "element", "system", "solve", "results", "analysis", "assembly", "model")


def imports(tree, package):
    if isinstance(tree, ast.If) and ast.unparse(tree.test) in (
        "TYPE_CHECKING",
        "typing.TYPE_CHECKING",
    ):
        for child in tree.orelse:
            yield from imports(child, package)
        return
    if isinstance(tree, ast.ImportFrom):
        mod = resolve_name("." * tree.level + (tree.module or ""), package)
        for name in tree.names:
            yield mod, name.name
    elif isinstance(tree, ast.Import):
        for name in tree.names:
            yield name.name, ""
    for child in ast.iter_child_nodes(tree):
        yield from imports(child, package)


def edges():
    for path in SHELLS.rglob("*.py"):
        module = ".".join(path.relative_to(SHELLS).with_suffix("").parts)
        package = ("tensyl.shells." + module).rpartition(".")[0]
        for target, symbol in imports(ast.parse(path.read_text()), package):
            if target == "tensyl.shells":
                yield module, "__init__", symbol
            elif target.startswith("tensyl.shells."):
                dest = target.removeprefix("tensyl.shells.")
                if (SHELLS.joinpath(*dest.split(".")) / (symbol + ".py")).is_file():
                    dest, symbol = f"{dest}.{symbol}", ""
                yield module, dest, symbol


def layer(name):
    head = name.split(".")[0]
    if head in ("assembly", "solution", "model"):
        return LAYERS.index("model")
    return len(LAYERS) if head == "__init__" else LAYERS.index(head)


def violations():
    graph = defaultdict(set)
    for source, dest, symbol in edges():
        graph[source].add(dest)
        if layer(source) < layer(dest):
            yield f"up {source} -> {dest}"
        if layer(source) != layer(dest):
            if symbol.startswith("_"):
                yield f"private {source} -> {dest}.{symbol}"
            if any(s.startswith("_") and s != "__init__" for s in dest.split(".")):
                yield f"private {source} -> {dest}"
    for start in graph:
        stack, seen = list(graph[start]), set()
        while stack:
            node = stack.pop()
            if node == start:
                yield f"cycle {start}"
                break
            if node not in seen:
                seen.add(node)
                stack.extend(graph.get(node, ()))


def complexities():
    report = subprocess.run(
        [
            "ruff",
            "check",
            "--select=C901",
            "--config=lint.mccabe.max-complexity=15",
            "--output-format=json",
            "--exit-zero",
            str(SHELLS),
        ],
        check=True,
        capture_output=True,
        text=True,
    )
    for item in json.loads(report.stdout):
        file = Path(item["filename"])
        row = item["location"]["row"]
        classes = [
            n.name
            for n in ast.parse(file.read_text()).body
            if isinstance(n, ast.ClassDef) and n.lineno < row <= (n.end_lineno or 0)
        ]
        yield f"complex {file.relative_to(SHELLS)} {'.'.join(classes)}{item['message']}"


def test_shell_boundaries():
    debt = set(violations())
    assert not {v for v in debt if v.startswith(("cycle ", "up ")) and layer(v.split()[1]) < 3}
    assert not (over_limit := list(complexities())), over_limit
    expected = {
        line for line in LEDGER.read_text().splitlines() if line and not line.startswith("#")
    }
    assert debt == expected, (
        f"New violations {debt - expected}. Retire fixed entries {expected - debt}."
    )
