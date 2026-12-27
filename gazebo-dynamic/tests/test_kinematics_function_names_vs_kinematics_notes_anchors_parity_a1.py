"""Static parity contract (#1165): scripts/kinematics.py function
names vs KINEMATICS_NOTES.md function anchors.

kinematics.py defines exactly one function, ik(p).  The notes name
that same anchor, `ik(p)`, exactly once, and state it is the only
function in the file (no FK function).  The only other backticked
call-shaped anchor in the notes is max(...), a builtin, not a
kinematics.py function.  Stdlib only; parsed as AST/text, the
target script is never imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
KINEMATICS = ROOT / "scripts" / "kinematics.py"
NOTES = ROOT / "KINEMATICS_NOTES.md"


def kinematics_functions():
    tree = ast.parse(KINEMATICS.read_text())
    return {
        node.name: [arg.arg for arg in node.args.args]
        for node in tree.body
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef))
    }


def notes_call_anchors():
    return set(re.findall(r"`([a-z_][a-z0-9_]*)\(", NOTES.read_text()))


def test_kinematics_defines_only_ik():
    assert kinematics_functions() == {"ik": ["p"]}


def test_notes_anchor_matches_kinematics_function():
    text = NOTES.read_text()
    assert text.count("`ik(p)`") == 1
    # max(...) is the only other call-shaped anchor; it is a builtin
    # used in the derivation, not a function defined in the script.
    assert notes_call_anchors() == {"ik", "max"}
    assert notes_call_anchors() - set(kinematics_functions()) == {"max"}
    assert set(kinematics_functions()) - notes_call_anchors() == set()
