"""Static parity contract (#1226): scripts/config_check.py check names
vs CONTROL.md check anchors.

Pins the exact ordered check names passed to ``report.add`` in
config_check.py, and exactly which of those names appear as whole
words in CONTROL.md (the doc-anchored subset) versus which do not
(the pinned divergence).  Stdlib only; parsed as AST/text, the target
script is never imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "config_check.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_CHECK_NAMES = [
    "belt_speed",
    "belt_track_bounds",
    "torque_cap",
    "suction_cap",
    "seeds",
    "seed_in_sdf",
]
EXPECTED_DOC_ANCHORED = ["seeds"]
EXPECTED_NOT_DOC_ANCHORED = [
    "belt_speed",
    "belt_track_bounds",
    "torque_cap",
    "suction_cap",
    "seed_in_sdf",
]


def check_names():
    tree = ast.parse(SCRIPT.read_text())
    names = []
    calls = [n for n in ast.walk(tree) if isinstance(n, ast.Call)]
    calls.sort(key=lambda n: (n.lineno, n.col_offset))
    for node in calls:
        if not isinstance(node, ast.Call):
            continue
        func = node.func
        if (
            isinstance(func, ast.Attribute)
            and func.attr == "add"
            and len(node.args) >= 2
            and isinstance(node.args[1], ast.Constant)
            and isinstance(node.args[1].value, str)
            and node.args[1].value not in names
        ):
            names.append(node.args[1].value)
    return names


def doc_anchored(names):
    text = DOC.read_text()
    return [
        name
        for name in names
        if re.search(r"\b" + re.escape(name) + r"\b", text)
    ]


def test_config_check_names_exact():
    assert check_names() == EXPECTED_CHECK_NAMES


def test_config_check_names_doc_anchored_subset():
    assert doc_anchored(check_names()) == EXPECTED_DOC_ANCHORED


def test_config_check_names_not_doc_anchored_divergence():
    anchored = doc_anchored(check_names())
    missing = [name for name in check_names() if name not in anchored]
    assert missing == EXPECTED_NOT_DOC_ANCHORED
