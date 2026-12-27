"""Static parity contract (#1285): preflight.py argparse flag
names vs RUNBOOK.md flag anchors.

preflight.py defines five --flags; RUNBOOK.md mentions four
--flag anchors (--seed/--cubes/--belt for gen_world/main, --exists
for pkg-config). The sets are disjoint -- RUNBOOK.md documents
none of preflight.py's flags. That divergence is pinned exactly:
adding/renaming a preflight flag or a RUNBOOK flag anchor fails
here first. Stdlib only; target code is parsed as AST/text, never
imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PREFLIGHT = ROOT / "scripts" / "preflight.py"
RUNBOOK = ROOT / "RUNBOOK.md"

EXPECTED_PREFLIGHT_FLAGS = {
    "allow-unbuilt-plugin", "json", "no-validate-world", "root",
    "strict",
}
EXPECTED_RUNBOOK_ANCHORS = {"belt", "cubes", "exists", "seed"}


def preflight_argparse_flags():
    tree = ast.parse(PREFLIGHT.read_text())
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


def test_preflight_argparse_flags_exact():
    flags = preflight_argparse_flags()
    assert len(flags) == len(set(flags)) == 5
    assert set(flags) == EXPECTED_PREFLIGHT_FLAGS


def test_runbook_flag_anchors_exact():
    assert set(runbook_flag_anchors()) == EXPECTED_RUNBOOK_ANCHORS


def test_preflight_flags_and_runbook_anchors_disjoint():
    # Pinned divergence: RUNBOOK.md documents no preflight flag.
    assert (
        set(preflight_argparse_flags())
        & set(runbook_flag_anchors())
        == set()
    )
