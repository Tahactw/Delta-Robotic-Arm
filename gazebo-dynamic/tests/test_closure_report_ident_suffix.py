"""Static parity contract (#4214): scripts/closure_report.py identifier-suffix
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
SCRIPT = ROOT / "scripts" / "closure_report.py"

EXPECTED_TOTAL = 345
EXPECTED_DISTINCT = 102
EXPECTED_DISTINCT_SUFFIXES = 96
EXPECTED_MAX_SUFFIX_FREQ = 26
EXPECTED_NO_UNDERSCORE_OCC = 314
EXPECTED_NO_UNDERSCORE_DISTINCT = 90
EXPECTED_SUFFIX_COUNTS = {'': 3, 'ArgumentParser': 1, 'COLUMN': 6, 'DictReader': 1, 'OSError': 1, 'ValueError': 4, 'abs': 3, 'abspath': 1, 'action': 1, 'append': 1, 'argparse': 1, 'args': 6, 'argument': 4, 'argv': 2, 'basename': 5, 'ceil': 1, 'chunk': 2, 'closure': 2, 'count': 3, 'csv': 2, 'default': 2, 'description': 1, 'dict': 3, 'digest': 9, 'digests': 3, 'dirname': 1, 'encoding': 1, 'exc': 1, 'exit': 1, 'fieldnames': 3, 'file': 2, 'float': 11, 'floor': 1, 'format': 1, 'get': 1, 'glob': 2, 'group': 1, 'handle': 4, 'hashlib': 1, 'header': 3, 'help': 1, 'here': 2, 'hexdigest': 1, 'high': 3, 'int': 4, 'items': 1, 'iter': 1, 'join': 1, 'label': 4, 'len': 4, 'line': 3, 'list': 7, 'low': 5, 'main': 2, 'match': 3, 'math': 2, 'max': 2, 'md5': 1, 'mm': 10, 'nargs': 1, 'newline': 1, 'open': 2, 'ordered': 8, 'os': 8, 'parser': 6, 'path': 26, 'paths': 7, 'pattern': 2, 'pct': 2, 'percentile': 2, 'print': 10, 'rank': 5, 'raw': 3, 're': 1, 'read': 1, 'reader': 5, 'report': 2, 'row': 2, 'search': 1, 'seen': 4, 'sorted': 3, 'stats': 15, 'stderr': 2, 'str': 12, 'strip': 1, 'sum': 2, 'summarize': 3, 'sys': 3, 't': 7, 'test': 3, 'thresholds': 7, 'type': 2, 'update': 1, 'v': 2, 'values': 18, 'worst': 6}
EXPECTED_FIRST = 'COLUMN'
EXPECTED_LAST = 'main'
EXPECTED_STREAM_SHA256 = "6f0aba7c9bdaed5893f805c4c0391a23101233eadb82e43a4edea870c0c37dc1"
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 345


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
        out += re.findall(r"closure_report identifier-suffix", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-suffix", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_closure_report_identifier_suffix_total_distinct_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_closure_report_identifier_suffix_tails_exact():
    counts = Counter(suffix(x) for x in identifier_stream())
    assert len(counts) == EXPECTED_DISTINCT_SUFFIXES
    assert max(counts.values()) == EXPECTED_MAX_SUFFIX_FREQ
    assert len(EXPECTED_SUFFIX_COUNTS) == EXPECTED_DISTINCT_SUFFIXES
    assert max(EXPECTED_SUFFIX_COUNTS.values()) == EXPECTED_MAX_SUFFIX_FREQ


def test_closure_report_identifier_suffix_no_underscore_exact():
    ids = identifier_stream()
    assert sum(1 for x in ids if "_" not in x) \
        == EXPECTED_NO_UNDERSCORE_OCC
    assert sum(1 for x in set(ids) if "_" not in x) \
        == EXPECTED_NO_UNDERSCORE_DISTINCT


def test_closure_report_identifier_suffix_distribution_exact():
    ids = identifier_stream()
    assert dict(sorted(Counter(suffix(x) for x in ids).items())) \
        == EXPECTED_SUFFIX_COUNTS
    assert sum(EXPECTED_SUFFIX_COUNTS.values()) == EXPECTED_TOTAL
    assert all("_" not in key for key in EXPECTED_SUFFIX_COUNTS)
    assert all(value > 0 for value in EXPECTED_SUFFIX_COUNTS.values())


def test_closure_report_identifier_suffix_probes():
    assert suffix("foo_bar_baz") == "baz"
    assert suffix("foo") == "foo"
    assert suffix("foo_") == ""
    assert suffix("Foo_Bar") == "Bar"
    assert suffix("") == ""
    assert suffix("a_b") == "b"


def test_closure_report_identifier_suffix_first_last_and_digest_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256


def test_closure_report_doc_identifier_suffix_anchors_empty_and_parity_gap():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
    assert len(identifier_stream()) - len(doc_anchors()) \
        == EXPECTED_PARITY_GAP
