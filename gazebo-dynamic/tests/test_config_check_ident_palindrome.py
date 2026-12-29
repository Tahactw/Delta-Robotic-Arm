"""Static parity contract (#4275): scripts/config_check.py identifier-palindrome
distribution/palindromes vs documented identifier-palindrome anchors.

Pins exact ast.parse identifier stats (identifiers are ast.Name.id,
ast.arg.arg, FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr and ast.keyword.arg when non-None, every occurrence;
palindrome = identifier exactly equals its reverse, case-sensitive,
as-is; single-character identifiers count as palindromes): total/distinct
identifiers, palindrome occurrence count, distinct palindrome count,
sorted distinct palindrome list, longest palindrome length,
non-palindrome occurrence count, full palindrome-occurrence distribution
by identifier length, first/last identifiers, a SHA-256 digest of the
ordered identifier stream, and documented ``identifier-palindrome``
anchors in repo Markdown docs (exact empty set; no occurrence).
Stdlib only; target script is parsed as text, never imported/executed.
"""
import ast
import hashlib
import re
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REPO = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts" / "config_check.py"

EXPECTED_TOTAL = 542
EXPECTED_DISTINCT = 132
EXPECTED_PALINDROME_COUNT = 16
EXPECTED_PALINDROME_DISTINCT = 7
EXPECTED_PALINDROMES_SORTED = ['I', 'a', 'b', 'c', 'e', 's', 'sys']
EXPECTED_LONGEST_PALINDROME = 3
EXPECTED_NON_PALINDROME = 526
EXPECTED_PALINDROME_BY_LENGTH = {1: 15, 3: 1}
EXPECTED_FIRST = 'TOL'
EXPECTED_LAST = 'main'
EXPECTED_STREAM_SHA256 = "f3e6e5693bd375385646821d627c09c274ce9a964c8f6ce5cf84ef8cfd89a5ff"
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0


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


def is_palindrome(identifier):
    return identifier == identifier[::-1]


def palindromes():
    return [x for x in identifier_stream() if is_palindrome(x)]


def doc_texts():
    return [p.read_text(errors="replace")
            for p in sorted(REPO.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"config_check identifier-palindrome", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-palindrome", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_config_check_identifier_palindrome_total_distinct_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_config_check_identifier_palindrome_counts_exact():
    pals = palindromes()
    assert len(pals) == EXPECTED_PALINDROME_COUNT
    assert len(set(pals)) == EXPECTED_PALINDROME_DISTINCT
    assert EXPECTED_PALINDROME_COUNT + EXPECTED_NON_PALINDROME \
        == EXPECTED_TOTAL


def test_config_check_identifier_palindrome_sorted_list_exact():
    assert sorted(set(palindromes())) == EXPECTED_PALINDROMES_SORTED
    assert len(EXPECTED_PALINDROMES_SORTED) \
        == EXPECTED_PALINDROME_DISTINCT
    assert all(is_palindrome(x) for x in EXPECTED_PALINDROMES_SORTED)


def test_config_check_identifier_palindrome_longest_and_nonpal_exact():
    pals = palindromes()
    assert max((len(x) for x in pals), default=0) \
        == EXPECTED_LONGEST_PALINDROME
    assert EXPECTED_TOTAL - len(pals) == EXPECTED_NON_PALINDROME


def test_config_check_identifier_palindrome_by_length_exact():
    assert dict(sorted(Counter(len(x) for x in palindromes()).items())) \
        == EXPECTED_PALINDROME_BY_LENGTH
    assert sum(EXPECTED_PALINDROME_BY_LENGTH.values()) \
        == EXPECTED_PALINDROME_COUNT


def test_config_check_identifier_palindrome_probes():
    assert is_palindrome("a")
    assert is_palindrome("aa")
    assert is_palindrome("aba")
    assert is_palindrome("ab_ba")
    assert not is_palindrome("Abba")
    assert not is_palindrome("ab")
    assert not is_palindrome("abc")


def test_config_check_identifier_palindrome_first_last_and_digest_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256


def test_config_check_doc_identifier_palindrome_anchors_empty():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
