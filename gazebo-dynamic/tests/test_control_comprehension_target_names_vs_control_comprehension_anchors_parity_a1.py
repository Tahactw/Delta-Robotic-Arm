"""Static parity contract (#1707): scripts/control.py comprehension target
variable names vs CONTROL.md control comprehension anchors.

Pins the exact comprehension count and kinds (list/set/dict/generator)
in control.py, the exact ordered comprehension target variable names
(every generator target, tuple targets flattened in source order), the
exact ordered unique target names, and exactly which of those names
appear as whole words in CONTROL.md (the doc-anchored subset) versus which
do not (the pinned divergence; CONTROL.md documents no comprehension
anchors, so any whole-word hits are incidental, not documented
anchors). Stdlib only; parsed as AST/text, the target script is never
imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "control.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_COMPREHENSIONS = [('ListComp', ['dt', 'jj']), ('GeneratorExp', ['dt', '_']), ('GeneratorExp', ['x']), ('GeneratorExp', ['x']), ('GeneratorExp', ['a', 'b']), ('GeneratorExp', ['x']), ('GeneratorExp', ['x']), ('GeneratorExp', ['p', 'd']), ('GeneratorExp', ['d']), ('GeneratorExp', ['d']), ('ListComp', ['i']), ('ListComp', ['u']), ('ListComp', ['v']), ('ListComp', ['v'])]
EXPECTED_TARGET_NAMES = ['dt', 'jj', 'dt', '_', 'x', 'x', 'a', 'b', 'x', 'x', 'p', 'd', 'd', 'd', 'i', 'u', 'v', 'v']
EXPECTED_UNIQUE_TARGET_NAMES = ['dt', 'jj', '_', 'x', 'a', 'b', 'p', 'd', 'i', 'u', 'v']
EXPECTED_DOC_ANCHORED = ['a', 'v']
EXPECTED_NOT_DOC_ANCHORED = ['dt', 'jj', '_', 'x', 'b', 'p', 'd', 'i', 'u']
EXPECTED_DOC_COMPREHENSION_WORD_COUNT = 0


def comprehensions():
    tree = ast.parse(SCRIPT.read_text())
    found = []

    def visit(node):
        if isinstance(
            node, (ast.ListComp, ast.SetComp, ast.DictComp, ast.GeneratorExp)
        ):
            targets = []
            for gen in node.generators:
                for sub in ast.walk(gen.target):
                    if isinstance(sub, ast.Name):
                        targets.append(sub.id)
            found.append((type(node).__name__, targets))
        for child in ast.iter_child_nodes(node):
            visit(child)

    visit(tree)
    return found


def target_names():
    return [name for _kind, names in comprehensions() for name in names]


def unique_target_names():
    names = []
    for name in target_names():
        if name not in names:
            names.append(name)
    return names


def doc_anchored(names):
    text = DOC.read_text()
    return [
        name
        for name in names
        if re.search(r"\b" + re.escape(name) + r"\b", text)
    ]


def test_control_comprehensions_exact():
    assert comprehensions() == EXPECTED_COMPREHENSIONS


def test_control_comprehension_target_names_exact():
    assert target_names() == EXPECTED_TARGET_NAMES


def test_control_comprehension_unique_target_names_exact():
    assert unique_target_names() == EXPECTED_UNIQUE_TARGET_NAMES


def test_control_comprehension_doc_anchored_subset():
    assert doc_anchored(unique_target_names()) == EXPECTED_DOC_ANCHORED


def test_control_comprehension_not_doc_anchored_divergence():
    names = unique_target_names()
    anchored = doc_anchored(names)
    missing = [name for name in names if name not in anchored]
    assert missing == EXPECTED_NOT_DOC_ANCHORED


def test_control_doc_comprehension_word_count_exact():
    text = DOC.read_text()
    count = len(re.findall(r"\bcomprehensions?\b", text, re.IGNORECASE))
    assert count == EXPECTED_DOC_COMPREHENSION_WORD_COUNT
