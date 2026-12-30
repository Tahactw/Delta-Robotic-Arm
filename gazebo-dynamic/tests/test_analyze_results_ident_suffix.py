"""Static parity contract (#4213): scripts/analyze_results.py identifier-suffix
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
SCRIPT = ROOT / "scripts" / "analyze_results.py"

EXPECTED_TOTAL = 1166
EXPECTED_DISTINCT = 185
EXPECTED_DISTINCT_SUFFIXES = 163
EXPECTED_MAX_SUFFIX_FREQ = 104
EXPECTED_NO_UNDERSCORE_OCC = 1024
EXPECTED_NO_UNDERSCORE_DISTINCT = 144
EXPECTED_SUFFIX_COUNTS = {'': 8, 'ArgumentParser': 2, 'COLORS': 9, 'FIELDS': 7, 'FileReport': 7, 'IGNORECASE': 2, 'Iterable': 1, 'JSONDecodeError': 1, 'OSError': 3, 'Optional': 15, 'Path': 17, 'RE': 4, 'Sequence': 4, 'SystemExit': 1, 'ValueError': 1, 'absolute': 1, 'action': 2, 'add': 8, 'aggregate': 3, 'all': 1, 'any': 2, 'append': 11, 'argparse': 2, 'args': 5, 'argument': 3, 'argv': 3, 'asdict': 1, 'belt': 2, 'bool': 6, 'box': 6, 'bytes': 1, 'c': 2, 'candidates': 2, 'cell': 2, 'cells': 2, 'colno': 1, 'color': 31, 'colors': 6, 'compile': 2, 'correct': 5, 'counted': 3, 'counts': 16, 'cube': 14, 'cubes': 33, 'cwd': 2, 'data': 26, 'dataclass': 1, 'deficient': 3, 'description': 1, 'dict': 11, 'digest': 4, 'dir': 4, 'directory': 3, 'dumps': 1, 'duplicates': 2, 'encoding': 1, 'entries': 5, 'entry': 8, 'enumerate': 2, 'error': 44, 'errors': 5, 'event': 17, 'events': 10, 'exc': 4, 'expanduser': 1, 'extend': 1, 'factory': 3, 'field': 3, 'file': 7, 'final': 8, 'float': 10, 'fmt': 12, 'found': 5, 'get': 23, 'glob': 3, 'group': 7, 'hashlib': 1, 'headers': 5, 'help': 3, 'hexdigest': 1, 'i': 6, 'indent': 1, 'index': 14, 'inputs': 6, 'int': 32, 'isfinite': 1, 'isinstance': 14, 'item': 3, 'items': 3, 'join': 4, 'json': 4, 'key': 3, 'label': 18, 'len': 13, 'line': 4, 'lineno': 1, 'lines': 8, 'list': 13, 'ljust': 1, 'loads': 1, 'lower': 1, 'main': 2, 'match': 15, 'matches': 7, 'math': 1, 'max': 1, 'message': 4, 'module': 1, 'msg': 1, 'name': 36, 'names': 2, 'nargs': 1, 'number': 6, 'object': 4, 'of': 7, 'p': 2, 'parent': 2, 'parser': 7, 'path': 30, 'paths': 3, 'payload': 2, 'percent': 3, 'pos': 5, 'print': 3, 'property': 1, 'r': 32, 'range': 1, 're': 4, 'report': 104, 'reports': 19, 'resolve': 2, 'resolved': 4, 'row': 4, 'rows': 5, 'rstrip': 1, 'search': 1, 'seed': 22, 'seen': 4, 'self': 2, 'set': 6, 'setattr': 1, 'setdefault': 1, 'sha256': 1, 'sorted': 21, 'status': 3, 'stderr': 1, 'str': 22, 'sum': 6, 'summary': 9, 'sys': 1, 'text': 3, 'time': 2, 'type': 6, 'unique': 6, 'v': 2, 'valid': 6, 'value': 30, 'values': 1, 'verified': 18, 'w': 2, 'warn': 3, 'warnings': 5, 'widths': 3}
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


def suffix(identifier):
    return identifier.rsplit("_", 1)[-1]


def doc_texts():
    return [p.read_text(errors="replace")
            for p in sorted(REPO_ROOT.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"analyze_results identifier-suffix", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-suffix", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_analyze_results_identifier_suffix_total_distinct_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_analyze_results_identifier_suffix_tails_exact():
    counts = Counter(suffix(x) for x in identifier_stream())
    assert len(counts) == EXPECTED_DISTINCT_SUFFIXES
    assert max(counts.values()) == EXPECTED_MAX_SUFFIX_FREQ
    assert len(EXPECTED_SUFFIX_COUNTS) == EXPECTED_DISTINCT_SUFFIXES
    assert max(EXPECTED_SUFFIX_COUNTS.values()) == EXPECTED_MAX_SUFFIX_FREQ


def test_analyze_results_identifier_suffix_no_underscore_exact():
    ids = identifier_stream()
    assert sum(1 for x in ids if "_" not in x) \
        == EXPECTED_NO_UNDERSCORE_OCC
    assert sum(1 for x in set(ids) if "_" not in x) \
        == EXPECTED_NO_UNDERSCORE_DISTINCT


def test_analyze_results_identifier_suffix_distribution_exact():
    ids = identifier_stream()
    assert dict(sorted(Counter(suffix(x) for x in ids).items())) \
        == EXPECTED_SUFFIX_COUNTS
    assert sum(EXPECTED_SUFFIX_COUNTS.values()) == EXPECTED_TOTAL
    assert all("_" not in key for key in EXPECTED_SUFFIX_COUNTS)
    assert all(value > 0 for value in EXPECTED_SUFFIX_COUNTS.values())


def test_analyze_results_identifier_suffix_probes():
    assert suffix("foo_bar_baz") == "baz"
    assert suffix("foo") == "foo"
    assert suffix("foo_") == ""
    assert suffix("Foo_Bar") == "Bar"
    assert suffix("") == ""
    assert suffix("a_b") == "b"


def test_analyze_results_identifier_suffix_first_last_and_digest_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256


def test_analyze_results_doc_identifier_suffix_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    assert len(identifier_stream()) - len(doc_anchors()) \
        == EXPECTED_PARITY_GAP
