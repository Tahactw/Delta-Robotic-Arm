"""Static parity contract (#1283): main.py argparse flag names vs
RUNBOOK.md flag anchors.

main.py defines eight --flags; RUNBOOK.md mentions four --flag
anchors, one of which (--exists) is pkg-config's, not main.py's.
Only --seed/--cubes/--belt are shared; main.py's other five flags
are undocumented in RUNBOOK.md. That divergence is pinned exactly:
adding/renaming a main.py flag or a RUNBOOK flag anchor fails here
first. Stdlib only; target code is parsed as AST/text, never
imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MAIN = ROOT / "scripts" / "main.py"
RUNBOOK = ROOT / "RUNBOOK.md"

EXPECTED_MAIN_FLAGS = {
    "belt", "control-realism", "cubes", "max-sim", "no-video",
    "seed", "video", "vision-realism",
}
EXPECTED_RUNBOOK_ANCHORS = {"belt", "cubes", "exists", "seed"}
EXPECTED_SHARED = {"belt", "cubes", "seed"}
EXPECTED_MAIN_ONLY = {
    "control-realism", "max-sim", "no-video", "video",
    "vision-realism",
}
EXPECTED_RUNBOOK_ONLY = {"exists"}


def main_argparse_flags():
    tree = ast.parse(MAIN.read_text())
    flags = []
    for node in ast.walk(tree):
        if (
            isinstance(node, ast.Call)
            and isinstance(node.func, ast.Attribute)
            and node.func.attr == "add_argument"
            and node.args
            and isinstance(node.args[0], ast.Constant)
            and isinstance(node.args[0].value, str)
            and node.args[0].value.startswith("--")
        ):
            flags.append(node.args[0].value[2:])
    return flags


def runbook_flag_anchors():
    return re.findall(r"--([a-z][a-z0-9-]*)", RUNBOOK.read_text())


def test_main_argparse_flags_exact():
    flags = main_argparse_flags()
    assert len(flags) == len(set(flags)) == 8
    assert set(flags) == EXPECTED_MAIN_FLAGS


def test_runbook_flag_anchors_exact():
    assert set(runbook_flag_anchors()) == EXPECTED_RUNBOOK_ANCHORS


def test_shared_and_divergent_flags_pinned():
    main_flags = set(main_argparse_flags())
    anchors = set(runbook_flag_anchors())
    assert main_flags & anchors == EXPECTED_SHARED
    # Pinned divergence: five main.py flags undocumented in
    # RUNBOOK.md; --exists is pkg-config's flag, not main.py's.
    assert main_flags - anchors == EXPECTED_MAIN_ONLY
    assert anchors - main_flags == EXPECTED_RUNBOOK_ONLY
