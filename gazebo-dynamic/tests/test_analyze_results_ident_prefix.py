"""Static parity contract (#4183): scripts/analyze_results.py identifier-prefix
distribution/roots vs documented identifier-prefix anchors.

Pins exact Python 3.12 ast.parse identifier stats (identifiers are
ast.Name.id, ast.arg.arg, FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr and ast.keyword.arg when non-None, every occurrence, in
pre-order; identifier-prefix = segment before the first underscore, the
whole identifier when it has no underscore, case as-is): total/distinct
identifiers, distinct prefixes, maximum prefix frequency, identifiers
with no underscore (occurrences/distinct), the full prefix->count
distribution, first/last identifiers, a SHA-256 digest of the full
ordered identifier stream, and documented ``identifier-prefix`` anchors
in Markdown under gazebo-dynamic/ (exact empty set; no
``identifier-prefix`` occurrence).
Stdlib only; target script is parsed as text, never imported/executed.
"""
import ast
import hashlib
import re
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "analyze_results.py"

EXPECTED_TOTAL = 1166
EXPECTED_DISTINCT = 185
EXPECTED_DISTINCT_PREFIXES = 168
EXPECTED_MAX_PREFIX_FREQ = 104
EXPECTED_NO_UNDERSCORE_OCC = 1024
EXPECTED_NO_UNDERSCORE_DISTINCT = 144
EXPECTED_PREFIX_COUNTS = {'': 8, 'ArgumentParser': 2, 'EVENT': 2, 'EXPECTED': 9, 'FINAL': 4, 'FileReport': 7, 'IGNORECASE': 2, 'Iterable': 1, 'JSONDecodeError': 1, 'OSError': 3, 'Optional': 15, 'Path': 17, 'REQUIRED': 3, 'SEED': 2, 'Sequence': 4, 'SystemExit': 1, 'ValueError': 1, 'absolute': 1, 'action': 2, 'add': 11, 'aggregate': 3, 'all': 1, 'analyze': 2, 'any': 2, 'append': 11, 'argparse': 2, 'args': 4, 'argv': 3, 'asdict': 1, 'belt': 2, 'bool': 6, 'build': 2, 'by': 3, 'c': 2, 'candidates': 2, 'cell': 2, 'cells': 2, 'colno': 1, 'color': 23, 'compile': 2, 'correct': 5, 'counts': 16, 'cube': 26, 'cubes': 30, 'cwd': 2, 'data': 26, 'dataclass': 1, 'default': 3, 'deficient': 3, 'description': 1, 'dict': 11, 'digest': 4, 'directory': 3, 'discover': 2, 'dumps': 1, 'duplicate': 7, 'encoding': 1, 'entry': 8, 'enumerate': 2, 'error': 44, 'errors': 5, 'event': 23, 'events': 10, 'exc': 4, 'expanduser': 1, 'expected': 5, 'extend': 1, 'field': 3, 'file': 1, 'filename': 5, 'final': 12, 'float': 10, 'fmt': 12, 'found': 5, 'get': 23, 'glob': 4, 'group': 7, 'hashlib': 1, 'headers': 5, 'help': 3, 'hexdigest': 1, 'i': 6, 'in': 4, 'indent': 1, 'index': 2, 'inputs': 4, 'int': 21, 'is': 23, 'isfinite': 1, 'isinstance': 14, 'item': 3, 'items': 3, 'join': 4, 'json': 4, 'key': 6, 'label': 18, 'len': 13, 'line': 4, 'lineno': 1, 'lines': 8, 'list': 13, 'ljust': 1, 'loads': 1, 'lower': 1, 'main': 2, 'mark': 2, 'match': 15, 'matches': 7, 'math': 1, 'max': 1, 'message': 4, 'msg': 1, 'name': 36, 'names': 2, 'nargs': 1, 'object': 4, 'p': 2, 'parent': 2, 'parse': 3, 'parser': 5, 'path': 30, 'paths': 3, 'payload': 2, 'pos': 5, 'print': 3, 'property': 1, 'r': 32, 'range': 1, 're': 4, 'read': 2, 'render': 2, 'report': 104, 'reports': 19, 'resolve': 2, 'resolved': 4, 'row': 4, 'rows': 5, 'rstrip': 1, 'script': 2, 'search': 1, 'seed': 12, 'seen': 10, 'self': 2, 'set': 6, 'setattr': 1, 'setdefault': 1, 'sha256': 1, 'sim': 2, 'sorted': 21, 'status': 3, 'stderr': 1, 'str': 22, 'strict': 1, 'sum': 6, 'summary': 9, 'sys': 1, 'total': 3, 'type': 6, 'unique': 6, 'v': 2, 'valid': 6, 'value': 30, 'values': 1, 'verified': 21, 'w': 2, 'warn': 3, 'warnings': 4, 'widths': 3}
EXPECTED_FIRST = 'REQUIRED_FIELDS'
EXPECTED_LAST = 'main'
EXPECTED_STREAM_SHA256 = "ffe1ff6bcb67ed7dbe34173e84f14ecdc1c2c349cee5aae2abdea78f879c3259"
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 1166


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


def prefix(identifier):
    return identifier.split("_", 1)[0]


def doc_texts():
    return [p.read_text(errors="replace") for p in sorted(ROOT.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"analyze_results identifier-prefix", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-prefix", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_analyze_results_identifier_prefix_total_distinct_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_analyze_results_identifier_prefix_roots_exact():
    counts = Counter(prefix(x) for x in identifier_stream())
    assert len(counts) == EXPECTED_DISTINCT_PREFIXES
    assert max(counts.values()) == EXPECTED_MAX_PREFIX_FREQ
    assert len(EXPECTED_PREFIX_COUNTS) == EXPECTED_DISTINCT_PREFIXES
    assert max(EXPECTED_PREFIX_COUNTS.values()) == EXPECTED_MAX_PREFIX_FREQ


def test_analyze_results_identifier_prefix_no_underscore_exact():
    ids = identifier_stream()
    assert sum(1 for x in ids if "_" not in x) \
        == EXPECTED_NO_UNDERSCORE_OCC
    assert sum(1 for x in set(ids) if "_" not in x) \
        == EXPECTED_NO_UNDERSCORE_DISTINCT


def test_analyze_results_identifier_prefix_distribution_exact():
    ids = identifier_stream()
    assert dict(sorted(Counter(prefix(x) for x in ids).items())) \
        == EXPECTED_PREFIX_COUNTS
    assert sum(EXPECTED_PREFIX_COUNTS.values()) == EXPECTED_TOTAL
    assert all("_" not in key for key in EXPECTED_PREFIX_COUNTS)
    assert all(value > 0 for value in EXPECTED_PREFIX_COUNTS.values())


def test_analyze_results_identifier_prefix_probes():
    assert prefix("foo_bar_baz") == "foo"
    assert prefix("foo") == "foo"
    assert prefix("_foo") == ""
    assert prefix("Foo_Bar") == "Foo"
    assert prefix("") == ""
    assert prefix("a_b") == "a"


def test_analyze_results_identifier_prefix_first_last_and_digest_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256


def test_analyze_results_doc_identifier_prefix_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    assert len(identifier_stream()) - len(doc_anchors()) \
        == EXPECTED_PARITY_GAP
