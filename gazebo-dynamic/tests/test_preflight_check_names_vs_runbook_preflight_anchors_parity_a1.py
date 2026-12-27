"""Static parity contract (#1227): scripts/preflight.py check names
vs RUNBOOK.md preflight anchors.

Pins the exact ordered ``Check`` group names and ``check_*`` function
names in preflight.py, and exactly which of those names appear in
RUNBOOK.md (the doc-anchored subset) versus which do not (the pinned
divergence).  Stdlib only; parsed as AST/text, the target script is
never imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "preflight.py"
DOC = ROOT / "RUNBOOK.md"

EXPECTED_CHECK_GROUPS = [
    "files",
    "python modules",
    "tools",
    "world validation",
    "colours",
]
EXPECTED_CHECK_FUNCTIONS = [
    "check_files",
    "check_modules",
    "check_tools",
    "check_world_validation",
    "check_colours",
]
EXPECTED_DOC_ANCHORED_GROUPS = []
EXPECTED_DOC_ANCHORED_FUNCTIONS = []


def check_groups():
    tree = ast.parse(SCRIPT.read_text())
    groups = []
    calls = [n for n in ast.walk(tree) if isinstance(n, ast.Call)]
    calls.sort(key=lambda n: (n.lineno, n.col_offset))
    for node in calls:
        if not isinstance(node, ast.Call):
            continue
        func = node.func
        if (
            isinstance(func, ast.Name)
            and func.id == "Check"
            and node.args
            and isinstance(node.args[0], ast.Constant)
            and isinstance(node.args[0].value, str)
            and node.args[0].value not in groups
        ):
            groups.append(node.args[0].value)
    return groups


def check_functions():
    tree = ast.parse(SCRIPT.read_text())
    return [
        node.name
        for node in tree.body
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef))
        and node.name.startswith("check_")
    ]


def doc_anchored(names):
    text = DOC.read_text()
    return [
        name
        for name in names
        if re.search(
            r"\b" + re.escape(name) + r"\b", text, re.IGNORECASE
        )
    ]


def test_preflight_check_groups_exact():
    assert check_groups() == EXPECTED_CHECK_GROUPS


def test_preflight_check_functions_exact():
    assert check_functions() == EXPECTED_CHECK_FUNCTIONS


def test_preflight_check_names_doc_anchored_subset():
    assert doc_anchored(check_groups()) == EXPECTED_DOC_ANCHORED_GROUPS
    assert (
        doc_anchored(check_functions())
        == EXPECTED_DOC_ANCHORED_FUNCTIONS
    )


def test_preflight_check_names_not_doc_anchored_divergence():
    anchored = doc_anchored(check_groups())
    missing = [name for name in check_groups() if name not in anchored]
    assert missing == EXPECTED_CHECK_GROUPS
    anchored_fns = doc_anchored(check_functions())
    missing_fns = [
        name for name in check_functions() if name not in anchored_fns
    ]
    assert missing_fns == EXPECTED_CHECK_FUNCTIONS
