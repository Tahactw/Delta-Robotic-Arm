"""Static parity contract (#1121): validate_world.py model names vs
pickplace.sdf model names.

validate_world.py is a generic SDF validator: it hardcodes no model
names from pickplace.sdf.  This pins that divergence exactly -- the
19 model names in the SDF, and the empty intersection with the string
constants in validate_world.py -- so adding a hardcoded model name to
the validator (or renaming a model in the world) fails here first.
Stdlib only; target code is parsed as AST/text, never imported.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
VALIDATE = ROOT / "scripts" / "validate_world.py"
SDF = ROOT / "worlds" / "pickplace.sdf"

EXPECTED_SDF_MODEL_NAMES = {
    "box_blue", "box_green", "box_red", "closeup_cam", "conveyor",
    "cube_0_red", "cube_1_green", "cube_2_blue", "cube_3_red",
    "cube_4_green", "cube_5_blue", "delta_robot", "ground", "main_cam",
    "rail-1", "rail1", "sort_table", "studio", "vision_cam",
}


def sdf_model_names():
    return re.findall(r'<model name="([^"]+)"', SDF.read_text())


def validate_string_constants():
    tree = ast.parse(VALIDATE.read_text())
    return {
        node.value
        for node in ast.walk(tree)
        if isinstance(node, ast.Constant) and isinstance(node.value, str)
    }


def test_sdf_model_names_exact():
    names = sdf_model_names()
    assert len(names) == 19
    assert len(set(names)) == 19
    assert set(names) == EXPECTED_SDF_MODEL_NAMES


def test_validate_world_hardcodes_no_sdf_model_name():
    # Pinned divergence: the validator is model-name agnostic.
    assert validate_string_constants() & EXPECTED_SDF_MODEL_NAMES == set()


def test_validate_world_requires_model_names_generically():
    tree = ast.parse(VALIDATE.read_text())
    required = None
    for node in ast.walk(tree):
        if isinstance(node, ast.Assign) and any(
            isinstance(t, ast.Name) and t.id == "REQUIRED_NAME_TAGS"
            for t in node.targets
        ):
            required = ast.literal_eval(node.value)
    assert required is not None
    assert "model" in required
