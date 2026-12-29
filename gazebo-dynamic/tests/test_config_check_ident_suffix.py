"""Static parity contract (#4215): scripts/config_check.py identifier-suffix
distribution/tails vs documented identifier-suffix anchors.

Pins exact ast.parse identifier stats (identifiers are ast.Name.id,
ast.arg.arg, FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr and ast.keyword.arg when non-None, every occurrence,
in pre-order; identifier-suffix = segment after the last underscore, the
whole identifier when it has no underscore, case as-is): total/distinct
identifiers, distinct suffixes, maximum suffix frequency, identifiers
with no underscore (occurrences/distinct), the full suffix->count
distribution, first/last identifiers, a SHA-256 digest of the full
ordered identifier stream, and documented ``identifier-suffix`` anchors
in repo Markdown docs (exact empty set; no ``identifier-suffix``
occurrence).
Stdlib only; target script is parsed as text, never imported/executed.
"""
import ast
import hashlib
import re
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REPO_ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts" / "config_check.py"

EXPECTED_TOTAL = 542
EXPECTED_DISTINCT = 132
EXPECTED_DISTINCT_SUFFIXES = 116
EXPECTED_MAX_SUFFIX_FREQ = 27
EXPECTED_NO_UNDERSCORE_OCC = 459
EXPECTED_NO_UNDERSCORE_DISTINCT = 108
EXPECTED_SUFFIX_COUNTS = {'': 3, 'ArgumentParser': 1, 'ET': 2, 'Exception': 1, 'I': 1, 'Match': 1, 'OSError': 1, 'ParseError': 9, 'Path': 9, 'Report': 3, 'TOL': 4, 'ValueError': 1, 'a': 2, 'abs': 1, 'action': 2, 'add': 17, 'all': 3, 'append': 2, 'argparse': 1, 'args': 10, 'argument': 7, 'argv': 2, 'ascii': 1, 'b': 2, 'belt': 2, 'book': 7, 'bool': 1, 'bounds': 9, 'c': 6, 'caps': 5, 'check': 4, 'checks': 8, 'close': 5, 'dataclass': 1, 'default': 21, 'defaults': 3, 'description': 1, 'detail': 2, 'dict': 5, 'doc': 7, 'dumps': 2, 'e': 2, 'efforts': 5, 'elem': 5, 'encoding': 1, 'exc': 7, 'exit': 1, 'factory': 1, 'failed': 4, 'failures': 4, 'field': 1, 'findtext': 2, 'flags': 2, 'float': 22, 'floats': 4, 'fromstring': 1, 'get': 5, 'group': 11, 'help': 3, 'high': 3, 'indent': 1, 'int': 14, 'isfinite': 1, 'iter': 2, 'json': 4, 'len': 1, 'list': 8, 'low': 3, 'main': 2, 'match': 9, 'math': 1, 'mm': 2, 'name': 2, 'object': 3, 'one': 9, 'overrides': 7, 'parent': 2, 'parser': 9, 'path': 3, 'pattern': 2, 'plugin': 4, 'print': 5, 'property': 2, 're': 3, 'readme': 5, 'report': 27, 'resolve': 1, 'root': 9, 'runbook': 5, 's': 2, 'sdf': 5, 'search': 1, 'seed': 2, 'seeds': 13, 'self': 6, 'set': 2, 'sh': 5, 'sorted': 3, 'splitlines': 1, 'status': 2, 'str': 21, 'strict': 1, 'strip': 1, 'suction': 7, 'sum': 2, 'sys': 1, 'tag': 5, 'text': 25, 'torque': 6, 'tuple': 2, 'type': 5, 'value': 3, 'values': 5, 'warnings': 4, 'what': 2, 'world': 5}
EXPECTED_FIRST = 'TOL'
EXPECTED_LAST = 'main'
EXPECTED_STREAM_SHA256 = "f3e6e5693bd375385646821d627c09c274ce9a964c8f6ce5cf84ef8cfd89a5ff"
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 542


def identifier_stream():
    tree = ast.parse(SCRIPT.read_text())
    out = []

    def walk(node):
        if isinstance(node, ast.Name):
            out.append(node.id)
        elif isinstance(node, ast.arg):
            out.append(node.arg)
        elif isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef,
                               ast.ClassDef)):
            out.append(node.name)
        elif isinstance(node, ast.Attribute):
            out.append(node.attr)
        elif isinstance(node, ast.keyword) and node.arg is not None:
            out.append(node.arg)
        for child in ast.iter_child_nodes(node):
            walk(child)

    walk(tree)
    return out


def suffix(identifier):
    return identifier.rsplit("_", 1)[-1]


def doc_texts():
    return [p.read_text(errors="replace")
            for p in sorted(REPO_ROOT.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"config_check identifier-suffix", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-suffix", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_config_check_identifier_suffix_total_distinct_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_config_check_identifier_suffix_tails_exact():
    counts = Counter(suffix(x) for x in identifier_stream())
    assert len(counts) == EXPECTED_DISTINCT_SUFFIXES
    assert max(counts.values()) == EXPECTED_MAX_SUFFIX_FREQ
    assert len(EXPECTED_SUFFIX_COUNTS) == EXPECTED_DISTINCT_SUFFIXES
    assert max(EXPECTED_SUFFIX_COUNTS.values()) == EXPECTED_MAX_SUFFIX_FREQ


def test_config_check_identifier_suffix_no_underscore_exact():
    ids = identifier_stream()
    assert sum(1 for x in ids if "_" not in x) \
        == EXPECTED_NO_UNDERSCORE_OCC
    assert sum(1 for x in set(ids) if "_" not in x) \
        == EXPECTED_NO_UNDERSCORE_DISTINCT


def test_config_check_identifier_suffix_distribution_exact():
    ids = identifier_stream()
    assert dict(sorted(Counter(suffix(x) for x in ids).items())) \
        == EXPECTED_SUFFIX_COUNTS
    assert sum(EXPECTED_SUFFIX_COUNTS.values()) == EXPECTED_TOTAL
    assert all("_" not in key for key in EXPECTED_SUFFIX_COUNTS)
    assert all(value > 0 for value in EXPECTED_SUFFIX_COUNTS.values())


def test_config_check_identifier_suffix_probes():
    assert suffix("foo_bar_baz") == "baz"
    assert suffix("foo") == "foo"
    assert suffix("foo_") == ""
    assert suffix("Foo_Bar") == "Bar"
    assert suffix("") == ""
    assert suffix("a_b") == "b"


def test_config_check_identifier_suffix_first_last_and_digest_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256


def test_config_check_doc_identifier_suffix_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    assert len(identifier_stream()) - len(doc_anchors()) \
        == EXPECTED_PARITY_GAP
