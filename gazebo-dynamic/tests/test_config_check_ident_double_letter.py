"""Static parity contract (#4305): scripts/config_check.py identifier-double-letter
distribution/double-letters vs documented identifier-double-letter anchors.

Pins exact ast.parse identifier stats (identifiers are ast.Name.id,
ast.arg.arg, FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr and ast.keyword.arg when non-None, every occurrence;
double-letter identifier = contains at least one pair of adjacent equal
alphabetic characters, case-sensitive, as-is, e.g. ``ll`` counts and
``lL`` does not; adjacent equal digits/underscores do not count):
total/distinct identifiers, double-letter occurrence count, distinct
double-letter count, sorted distinct double-letter list, longest
adjacent-equal-letter run length, non-double-letter occurrence count,
full distribution by number of double-letter pairs per identifier
occurrence (over all occurrences, 0 included; a run of three equal
letters contributes two pairs), full distribution by doubled letter
(each adjacent equal pair contributes its letter), first/last
identifiers, a SHA-256 digest of the ordered identifier stream, and
documented ``identifier-double-letter`` anchors in repo Markdown docs
(exact empty set; no occurrence).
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
EXPECTED_DOUBLE_LETTER_COUNT = 111
EXPECTED_DOUBLE_LETTER_DISTINCT = 25
EXPECTED_DOUBLE_LETTERS_SORTED = ['OSError', 'ParseError', 'ValueError', 'add', 'add_argument', 'all', 'append', 'belt_mm', 'book', 'book_seeds', 'bool', 'dataclass', 'doc_seeds', 'efforts', 'ensure_ascii', 'overrides', 'parse_runbook', 'pattern', 'root', 'runbook', 'sdf_seeds', 'seed', 'seed_default', 'seed_values', 'seeds_match']
EXPECTED_LONGEST_RUN = 2
EXPECTED_NON_DOUBLE_LETTER = 431
EXPECTED_BY_PAIR_COUNT = {0: 431, 1: 108, 2: 3}
EXPECTED_BY_DOUBLED_LETTER = {'d': 24, 'e': 31, 'f': 5, 'i': 1, 'l': 3, 'm': 2, 'o': 25, 'p': 2, 'r': 18, 's': 1, 't': 2}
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


def doubled_letters(identifier):
    return [identifier[i] for i in range(len(identifier) - 1)
            if identifier[i] == identifier[i + 1]
            and identifier[i].isalpha()]


def is_double_letter(identifier):
    return bool(doubled_letters(identifier))


def double_letters():
    return [x for x in identifier_stream() if is_double_letter(x)]


def longest_run(identifier):
    best = cur = 1 if identifier else 0
    for i in range(1, len(identifier)):
        if identifier[i] == identifier[i - 1] \
                and identifier[i].isalpha():
            cur += 1
        else:
            cur = 1
        best = max(best, cur)
    return best


def doc_texts():
    return [p.read_text(errors="replace")
            for p in sorted(REPO.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"config_check identifier-double-letter", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-double-letter", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_config_check_identifier_double_letter_total_distinct_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_config_check_identifier_double_letter_counts_exact():
    dl = double_letters()
    assert len(dl) == EXPECTED_DOUBLE_LETTER_COUNT
    assert len(set(dl)) == EXPECTED_DOUBLE_LETTER_DISTINCT
    assert EXPECTED_DOUBLE_LETTER_COUNT \
        + EXPECTED_NON_DOUBLE_LETTER == EXPECTED_TOTAL


def test_config_check_identifier_double_letter_sorted_list_exact():
    assert sorted(set(double_letters())) \
        == EXPECTED_DOUBLE_LETTERS_SORTED
    assert len(EXPECTED_DOUBLE_LETTERS_SORTED) \
        == EXPECTED_DOUBLE_LETTER_DISTINCT
    assert all(is_double_letter(x)
               for x in EXPECTED_DOUBLE_LETTERS_SORTED)


def test_config_check_identifier_double_letter_longest_and_non_exact():
    ids = identifier_stream()
    assert max((longest_run(x) for x in ids), default=0) \
        == EXPECTED_LONGEST_RUN
    assert EXPECTED_TOTAL - len(double_letters()) \
        == EXPECTED_NON_DOUBLE_LETTER


def test_config_check_identifier_double_letter_distributions_exact():
    ids = identifier_stream()
    assert dict(sorted(Counter(
        len(doubled_letters(x)) for x in ids).items())) \
        == EXPECTED_BY_PAIR_COUNT
    assert sum(EXPECTED_BY_PAIR_COUNT.values()) == EXPECTED_TOTAL
    assert dict(sorted(Counter(
        letter for x in ids
        for letter in doubled_letters(x)).items())) \
        == EXPECTED_BY_DOUBLED_LETTER
    assert sum(EXPECTED_BY_DOUBLED_LETTER.values()) == sum(
        pairs * count
        for pairs, count in EXPECTED_BY_PAIR_COUNT.items())


def test_config_check_identifier_double_letter_probes():
    assert is_double_letter("ll")
    assert is_double_letter("hello")
    assert doubled_letters("lll") == ["l", "l"]
    assert longest_run("helllo") == 3
    assert not is_double_letter("lL")
    assert not is_double_letter("a11")
    assert not is_double_letter("a__b")
    assert not is_double_letter("abc")


def test_config_check_identifier_double_letter_first_last_digest_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256


def test_config_check_doc_identifier_double_letter_anchors_empty():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
