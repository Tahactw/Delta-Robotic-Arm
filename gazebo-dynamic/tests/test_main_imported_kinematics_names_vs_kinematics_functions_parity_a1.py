"""Static parity contract (#1256): main.py imported kinematics names vs
kinematics.py function names.

main.py imports exactly ``ik`` from kinematics, and ``ik`` is the only
top-level function kinematics defines -- exact parity, no divergence.
The module-level constants in kinematics (Rb/Rp/L1/L2/ZB/PHIS) are not
imported by main.py; that subset relationship is pinned too, so a new
kinematics function, a renamed import, or main.py starting to import a
constant fails here first. Stdlib only; target code is parsed as AST,
never imported or executed.
"""
import ast
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MAIN = ROOT / "scripts" / "main.py"
KINEMATICS = ROOT / "scripts" / "kinematics.py"

EXPECTED_IMPORTED = {"ik"}
EXPECTED_FUNCTIONS = {"ik"}
EXPECTED_CONSTANTS = {"L1", "L2", "PHIS", "Rb", "Rp", "ZB"}


def imported_kinematics_names():
    tree = ast.parse(MAIN.read_text())
    names = []
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom) and node.module == "kinematics":
            names.extend(alias.name for alias in node.names)
    return names


def kinematics_top_level():
    tree = ast.parse(KINEMATICS.read_text())
    functions = []
    constants = []
    for node in tree.body:
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
            functions.append(node.name)
        elif isinstance(node, ast.Assign):
            for target in node.targets:
                if isinstance(target, ast.Name):
                    constants.append(target.id)
                elif isinstance(target, ast.Tuple):
                    constants.extend(
                        elt.id for elt in target.elts
                        if isinstance(elt, ast.Name)
                    )
    return functions, constants


def test_main_imports_exactly_ik_from_kinematics():
    names = imported_kinematics_names()
    assert len(names) == len(set(names)) == 1
    assert set(names) == EXPECTED_IMPORTED


def test_kinematics_defines_exactly_ik():
    functions, _ = kinematics_top_level()
    assert len(functions) == len(set(functions)) == 1
    assert set(functions) == EXPECTED_FUNCTIONS


def test_imported_names_equal_kinematics_functions():
    functions, _ = kinematics_top_level()
    assert set(imported_kinematics_names()) == set(functions)


def test_main_imports_no_kinematics_constant():
    _, constants = kinematics_top_level()
    assert set(constants) == EXPECTED_CONSTANTS
    assert set(imported_kinematics_names()) & EXPECTED_CONSTANTS == set()
