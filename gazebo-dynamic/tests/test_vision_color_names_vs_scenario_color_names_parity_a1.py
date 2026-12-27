"""Static parity contract (#1166): scripts/vision.py colour names
vs scripts/scenario.py colour names.

vision.py HSV_RANGES covers red/green/blue only.  scenario.py
COLORS and COLOR_ORDER carry those three plus yellow (the optional
4th colour).  Yellow therefore has no built-in HSV range in
vision.py -- that divergence is pinned exactly.  Stdlib only;
parsed as AST, the target scripts are never imported or executed.
"""
import ast
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
VISION = ROOT / "scripts" / "vision.py"
SCENARIO = ROOT / "scripts" / "scenario.py"


def dict_keys(path, name):
    tree = ast.parse(path.read_text())
    for node in tree.body:
        if (isinstance(node, ast.Assign)
                and any(isinstance(t, ast.Name) and t.id == name
                        for t in node.targets)
                and isinstance(node.value, ast.Dict)):
            return [key.value for key in node.value.keys]
    raise AssertionError(f"{name} dict not found in {path}")


def list_values(path, name):
    tree = ast.parse(path.read_text())
    for node in tree.body:
        if (isinstance(node, ast.Assign)
                and any(isinstance(t, ast.Name) and t.id == name
                        for t in node.targets)
                and isinstance(node.value, ast.List)):
            return [elt.value for elt in node.value.elts]
    raise AssertionError(f"{name} list not found in {path}")


def test_vision_hsv_colour_names_exact():
    assert dict_keys(VISION, "HSV_RANGES") == ["red", "green", "blue"]


def test_scenario_colour_names_exact():
    assert dict_keys(SCENARIO, "COLORS") == [
        "red", "green", "blue", "yellow"]
    assert list_values(SCENARIO, "COLOR_ORDER") == [
        "red", "green", "blue", "yellow"]


def test_yellow_divergence_pinned():
    vision = set(dict_keys(VISION, "HSV_RANGES"))
    scenario = set(dict_keys(SCENARIO, "COLORS"))
    assert vision < scenario
    assert scenario - vision == {"yellow"}
    assert vision - scenario == set()
