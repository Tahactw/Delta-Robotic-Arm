"""Static contract for legacy pickplace/scripts/gen_world.py (A20).

Exact whole-source pin: any append/removal/rewording fails. Static AST/text
only; never imports or executes the source. Pins legacy as-is, does not
upgrade it to canonical/verified or endorse geometry/physics values.
"""
import ast
import hashlib
import pathlib

SRC = pathlib.Path(__file__).resolve().parents[2] / "pickplace" / "scripts" / "gen_world.py"


def _data():
    return SRC.read_bytes()


def _tree():
    return ast.parse(_data().decode("utf-8"))


def test_exact_whole_source_pin():
    data = _data()
    assert len(data) == 12459
    assert hashlib.sha256(data).hexdigest() == (
        "420bb64febd30e9d9a862a9478f2220c93381626dcfe7a3de876f8555e784eb1"
    )


def test_shebang_docstring_imports():
    text = _data().decode("utf-8")
    assert text.startswith("#!/usr/bin/env python3\n")
    tree = _tree()
    assert ast.get_docstring(tree).startswith("Generate polished pick-and-place world SDF")
    imports = [n for n in tree.body if isinstance(n, ast.Import)]
    assert [[a.name for a in n.names] for n in imports] == [["math", "os", "random", "re"]]


def test_constants():
    tree = _tree()
    assigns = {}
    for node in tree.body:
        if isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
            assigns[node.targets[0].id] = ast.get_source_segment(_data().decode("utf-8"), node)
    for name in ["ROOT", "SEED", "BELT_TOP", "BELT_SPEED", "CUBE", "COLORS", "BOX_X", "BOX_Y"]:
        assert name in assigns, name
    assert '"SEED", "7"' in assigns["SEED"]
    assert assigns["BELT_TOP"] == "BELT_TOP = -0.004"
    assert '"BELT_SPEED", "0.05"' in assigns["BELT_SPEED"]
    assert assigns["CUBE"] == "CUBE = 0.032"
    assert assigns["BOX_Y"] == "BOX_Y = 0.175"


def test_function_set_signatures_order():
    tree = _tree()
    funcs = [n for n in tree.body if isinstance(n, ast.FunctionDef)]
    assert [f.name for f in funcs] == [
        "mat", "box_visual", "box_collision", "static_box",
        "robot_models", "conveyor", "boxes", "cubes", "world",
    ]
    sigs = {f.name: [a.arg for a in f.args.args] for f in funcs}
    assert sigs["mat"] == ["rgb", "a"]
    assert sigs["box_visual"] == ["name", "size", "rgb", "pose"]
    assert sigs["box_collision"] == ["name", "size", "pose", "mu"]
    assert sigs["static_box"] == ["name", "pose", "size", "rgb", "collide", "mu"]
    for name in ["robot_models", "conveyor", "boxes", "cubes", "world"]:
        assert sigs[name] == []
