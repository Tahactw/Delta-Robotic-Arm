"""Static parity contract (#1198): scripts/control.py function
names vs CONTROL.md function anchors.

control.py defines move_duration and gravity_inertia_feedforward
(plus private _require_finite) and classes SCurveProfile,
PathSegment, FeedforwardParams, TorqueController,
BacklashCompensator, DropPlanner, PhaseLogger, ActuatorModel.
CONTROL.md anchors SCurveProfile, PathSegment, FeedforwardParams,
DropPlanner, control.move_duration and control.ActuatorModel; it
never names _require_finite, gravity_inertia_feedforward,
TorqueController, BacklashCompensator or PhaseLogger.  Pinned
exactly.  Stdlib only; parsed as AST/text, never executed.
"""
import ast
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CONTROL_PY = ROOT / "scripts" / "control.py"
CONTROL_MD = ROOT / "CONTROL.md"

CONTROL_FUNCTIONS = [
    "_require_finite", "move_duration",
    "gravity_inertia_feedforward",
]
CONTROL_CLASSES = [
    "SCurveProfile", "PathSegment", "FeedforwardParams",
    "TorqueController", "BacklashCompensator", "DropPlanner",
    "PhaseLogger", "ActuatorModel",
]
MD_ANCHORED = {
    "SCurveProfile", "PathSegment", "FeedforwardParams",
    "DropPlanner", "move_duration", "ActuatorModel",
}
MD_UNNAMED = {
    "_require_finite", "gravity_inertia_feedforward",
    "TorqueController", "BacklashCompensator", "PhaseLogger",
}


def control_defs():
    tree = ast.parse(CONTROL_PY.read_text())
    functions = [n.name for n in tree.body
                 if isinstance(n, ast.FunctionDef)]
    classes = [n.name for n in tree.body
               if isinstance(n, ast.ClassDef)]
    return functions, classes


def test_control_function_and_class_names_exact():
    functions, classes = control_defs()
    assert functions == CONTROL_FUNCTIONS
    assert classes == CONTROL_CLASSES


def test_control_md_anchors_pinned_divergence():
    text = CONTROL_MD.read_text()
    for name in MD_ANCHORED:
        assert name in text, name
    assert "`control.move_duration`" in text
    assert "`control.ActuatorModel`" in text
    for name in MD_UNNAMED:
        assert name not in text, name
    functions, classes = control_defs()
    assert MD_ANCHORED | MD_UNNAMED == set(functions) | set(classes)
    assert MD_ANCHORED.isdisjoint(MD_UNNAMED)
