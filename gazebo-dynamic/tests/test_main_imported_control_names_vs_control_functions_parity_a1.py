"""Static parity contract (#1257): main.py imported control names vs
control.py function names.

main.py imports exactly PathSegment, move_duration and ActuatorModel
from control. control.py defines eleven top-level functions/classes;
the other eight (including DropPlanner, which control's docstring
still describes as used by main.py) are not imported by main.py.
That subset/divergence is pinned exactly: every imported name must
exist in control, and adding/removing a control definition or a
main.py control import fails here first. Stdlib only; target code is
parsed as AST, never imported or executed.
"""
import ast
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MAIN = ROOT / "scripts" / "main.py"
CONTROL = ROOT / "scripts" / "control.py"

EXPECTED_IMPORTED = {"ActuatorModel", "PathSegment", "move_duration"}
EXPECTED_DEFINED = {
    "ActuatorModel",
    "BacklashCompensator",
    "DropPlanner",
    "FeedforwardParams",
    "PathSegment",
    "PhaseLogger",
    "SCurveProfile",
    "TorqueController",
    "_require_finite",
    "gravity_inertia_feedforward",
    "move_duration",
}
EXPECTED_NOT_IMPORTED = EXPECTED_DEFINED - EXPECTED_IMPORTED


def imported_control_names():
    tree = ast.parse(MAIN.read_text())
    names = []
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom) and node.module == "control":
            names.extend(alias.name for alias in node.names)
    return names


def control_top_level_definitions():
    tree = ast.parse(CONTROL.read_text())
    return [
        node.name
        for node in tree.body
        if isinstance(
            node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)
        )
    ]


def test_main_imports_exactly_three_control_names():
    names = imported_control_names()
    assert len(names) == len(set(names)) == 3
    assert set(names) == EXPECTED_IMPORTED


def test_control_defines_exactly_eleven_top_level_names():
    defined = control_top_level_definitions()
    assert len(defined) == len(set(defined)) == 11
    assert set(defined) == EXPECTED_DEFINED


def test_every_imported_control_name_is_defined():
    assert set(imported_control_names()) <= set(
        control_top_level_definitions()
    )


def test_unimported_control_definitions_pinned():
    # Pinned divergence: these exist in control.py but main.py does
    # not import them (DropPlanner included, despite the docstring).
    defined = set(control_top_level_definitions())
    assert defined - set(imported_control_names()) == EXPECTED_NOT_IMPORTED
    assert len(EXPECTED_NOT_IMPORTED) == 8
