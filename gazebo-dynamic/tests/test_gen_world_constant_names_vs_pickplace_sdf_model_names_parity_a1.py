"""Static parity contract (#1258): gen_world.py constant names vs
pickplace.sdf model names.

gen_world.py defines three module-level constants (HOME, Q0, ELB);
none of them is a model name in pickplace.sdf, whose 19 model names
are pinned exactly here. The empty intersection (also case-folded)
is the pinned divergence: renaming a constant to a model name, adding
a gen_world constant, or renaming/adding an SDF model fails here
first. Stdlib only; target code is parsed as AST/text, never imported
or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
GEN_WORLD = ROOT / "scripts" / "gen_world.py"
SDF = ROOT / "worlds" / "pickplace.sdf"

EXPECTED_CONSTANTS = {"ELB", "HOME", "Q0"}
EXPECTED_SDF_MODEL_NAMES = {
    "box_blue", "box_green", "box_red", "closeup_cam", "conveyor",
    "cube_0_red", "cube_1_green", "cube_2_blue", "cube_3_red",
    "cube_4_green", "cube_5_blue", "delta_robot", "ground", "main_cam",
    "rail-1", "rail1", "sort_table", "studio", "vision_cam",
}


def gen_world_constant_names():
    tree = ast.parse(GEN_WORLD.read_text())
    names = []
    for node in tree.body:
        if isinstance(node, ast.Assign):
            for target in node.targets:
                if isinstance(target, ast.Name) and target.id.isupper():
                    names.append(target.id)
                elif isinstance(target, ast.Tuple):
                    names.extend(
                        elt.id
                        for elt in target.elts
                        if isinstance(elt, ast.Name) and elt.id.isupper()
                    )
    return names


def sdf_model_names():
    return re.findall(r'<model name="([^"]+)"', SDF.read_text())


def test_gen_world_constants_exact():
    names = gen_world_constant_names()
    assert len(names) == len(set(names)) == 3
    assert set(names) == EXPECTED_CONSTANTS


def test_sdf_model_names_exact():
    names = sdf_model_names()
    assert len(names) == len(set(names)) == 19
    assert set(names) == EXPECTED_SDF_MODEL_NAMES


def test_no_gen_world_constant_is_an_sdf_model_name():
    # Pinned divergence: constants and model names are disjoint,
    # even case-folded.
    constants = set(gen_world_constant_names())
    models = set(sdf_model_names())
    assert constants & models == set()
    assert {name.lower() for name in constants} & models == set()
