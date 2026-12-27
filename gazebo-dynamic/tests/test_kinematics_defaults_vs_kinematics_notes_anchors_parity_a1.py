"""Static parity contract (#1311): kinematics.py default argument
values vs KINEMATICS_NOTES.md default anchors.

kinematics.py defines a single function, ik(p), with no default
argument values at all; the geometric constants live at module level
and KINEMATICS_NOTES.md anchors those constants (with values) instead
of any function default.  This pins that shape exactly -- no defaults
in code, no "default" anchor in the notes, and the module constants
matching the notes table -- so adding a default (or changing a
constant without updating the notes) fails here first.
Stdlib only; target code is parsed as AST/text, never imported.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
KINEMATICS = ROOT / "scripts" / "kinematics.py"
NOTES = ROOT / "KINEMATICS_NOTES.md"

EXPECTED_MODULE_CONSTANTS = {
    "Rb": 0.07465,
    "Rp": 0.0347,
    "L1": 0.1299,
    "L2": 0.3157,
    "ZB": 0.62,
}


def kinematics_tree():
    return ast.parse(KINEMATICS.read_text())


def test_kinematics_has_no_default_argument_values():
    functions = [
        node for node in kinematics_tree().body
        if isinstance(node, ast.FunctionDef)
    ]
    assert [node.name for node in functions] == ["ik"]
    ik = functions[0]
    assert [arg.arg for arg in ik.args.args] == ["p"]
    assert ik.args.defaults == []
    assert ik.args.kw_defaults == []
    assert ik.args.kwonlyargs == []


def test_notes_anchor_no_default():
    # Pinned divergence: the notes document constants, not defaults.
    text = NOTES.read_text()
    assert "default" not in text.lower()
    assert "`ik(p)`" in text


def test_module_constants_match_notes_table():
    tree = kinematics_tree()
    constants = {}
    for node in tree.body:
        if not isinstance(node, ast.Assign):
            continue
        targets = node.targets[0]
        if isinstance(targets, ast.Tuple) and isinstance(
            node.value, ast.Tuple
        ):
            for target, value in zip(targets.elts, node.value.elts):
                if isinstance(target, ast.Name):
                    constants[target.id] = ast.literal_eval(value)
        elif isinstance(targets, ast.Name) and isinstance(
            node.value, ast.Constant
        ):
            constants[targets.id] = node.value.value
    assert constants == EXPECTED_MODULE_CONSTANTS

    text = NOTES.read_text()
    for name, value in EXPECTED_MODULE_CONSTANTS.items():
        pattern = rf"\|\s*`{name}`\s*\|\s*{re.escape(repr(value))}\s*\|"
        assert re.search(pattern, text), name
