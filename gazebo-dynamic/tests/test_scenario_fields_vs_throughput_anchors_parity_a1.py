"""Static parity contract (#1312): scenario.py dataclass field names
vs THROUGHPUT.md scenario field anchors.

Scenario is not a dataclass: it is a plain class whose fields are
assigned in __init__ from environment variables.  THROUGHPUT.md
anchors the environment-variable names, not the Python field names.
This pins that divergence exactly -- the __init__ field list, the
absence of a @dataclass decorator, and which field names THROUGHPUT.md
does and does not mention -- so converting Scenario to a dataclass or
renaming a field fails here first.
Stdlib only; target code is parsed as AST/text, never imported.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCENARIO = ROOT / "scripts" / "scenario.py"
THROUGHPUT = ROOT / "THROUGHPUT.md"

EXPECTED_FIELDS = [
    "seed", "cubes", "belt_speed", "n_colors", "mass_kg", "size_m",
    "mixed_sizes", "arrival_gap_s", "spacing_jitter", "speed_scale",
]

# Field names THROUGHPUT.md happens to mention as plain words; the
# remaining fields are anchored only via their env-var names.
EXPECTED_MENTIONED_FIELDS = {"seed", "cubes"}


def scenario_class():
    tree = ast.parse(SCENARIO.read_text())
    classes = [
        node for node in tree.body if isinstance(node, ast.ClassDef)
    ]
    assert [node.name for node in classes] == ["Scenario"]
    return classes[0]


def test_scenario_is_not_a_dataclass():
    cls = scenario_class()
    decorators = [
        ast.unparse(decorator) for decorator in cls.decorator_list
    ]
    assert decorators == []
    annotated_fields = [
        node.target.id for node in cls.body
        if isinstance(node, ast.AnnAssign)
        and isinstance(node.target, ast.Name)
    ]
    assert annotated_fields == []


def test_scenario_init_fields_exact():
    cls = scenario_class()
    init = next(
        node for node in cls.body
        if isinstance(node, ast.FunctionDef) and node.name == "__init__"
    )
    fields = []
    for node in ast.walk(init):
        if isinstance(node, ast.Assign):
            for target in node.targets:
                if (
                    isinstance(target, ast.Attribute)
                    and isinstance(target.value, ast.Name)
                    and target.value.id == "self"
                    and target.attr not in fields
                ):
                    fields.append(target.attr)
    assert fields == EXPECTED_FIELDS


def test_throughput_field_anchors_pinned():
    text = THROUGHPUT.read_text()
    mentioned = {
        name for name in EXPECTED_FIELDS
        if re.search(rf"\b{re.escape(name)}\b", text)
    }
    assert mentioned == EXPECTED_MENTIONED_FIELDS
    # The doc anchors scenario inputs by env-var name instead.
    for env_name in ("ARRIVAL_GAP_S", "BELT_SPEED", "CUBES", "N_COLORS"):
        assert env_name in text
