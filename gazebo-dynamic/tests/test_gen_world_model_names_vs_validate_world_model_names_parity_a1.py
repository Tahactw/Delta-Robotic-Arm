"""Static parity contract (#1196): scripts/gen_world.py
model/include names vs scripts/validate_world.py model names.

gen_world.py emits literal models delta_robot, ground, studio,
conveyor, sort_table, main_cam, vision_cam, closeup_cam, plus
templated rail{sgn} and {name} (cube/boxbin, called as box_<color>
and the scenario cube name).  It emits no <include> at all.
validate_world.py is a generic validator: it hardcodes none of
those model names (its only model anchor is the "model" tag in
REQUIRED_NAME_TAGS).  That divergence is pinned exactly.
Stdlib only; parsed as text/AST, target code never executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
GEN_WORLD = ROOT / "scripts" / "gen_world.py"
VALIDATE = ROOT / "scripts" / "validate_world.py"

LITERAL_MODELS = {
    "delta_robot", "ground", "studio", "conveyor", "sort_table",
    "main_cam", "vision_cam", "closeup_cam",
}
TEMPLATED_MODELS = {"rail{sgn}", "{name}"}


def gen_world_model_names():
    return set(re.findall(r'<model name="([^"]+)"',
                          GEN_WORLD.read_text()))


def test_gen_world_model_names_exact():
    assert gen_world_model_names() == LITERAL_MODELS | TEMPLATED_MODELS
    text = GEN_WORLD.read_text()
    assert '<model name="rail{sgn}"' in text
    assert 'boxbin(f"box_{c}"' in text
    assert 'cube(cube_spec["name"]' in text


def test_no_include_models():
    assert "<include" not in GEN_WORLD.read_text()
    assert "<include" not in VALIDATE.read_text()


def test_validate_world_hardcodes_no_model_names():
    text = VALIDATE.read_text()
    for name in LITERAL_MODELS:
        assert f'"{name}"' not in text, name
        assert f"'{name}'" not in text, name
    tree = ast.parse(text)
    for node in tree.body:
        if (isinstance(node, ast.Assign)
                and any(isinstance(t, ast.Name)
                        and t.id == "REQUIRED_NAME_TAGS"
                        for t in node.targets)):
            tags = {elt.value for elt in node.value.elts}
            assert "model" in tags
            assert tags.isdisjoint(LITERAL_MODELS)
            break
    else:
        raise AssertionError("REQUIRED_NAME_TAGS not found")
