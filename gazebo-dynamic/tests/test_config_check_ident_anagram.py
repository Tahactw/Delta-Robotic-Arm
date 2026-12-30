"""Static parity contract (#4395): scripts/config_check.py identifier-anagram
distribution/anagrams vs documented identifier-anagram anchors.

Pins exact ast.parse identifier stats (identifiers are ast.Name.id,
ast.arg.arg, FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr and ast.keyword.arg when non-None, every occurrence;
anagram signature is the sorted ASCII letters of the identifier,
lowercased, with digits and ``_`` excluded; an anagram group is a
signature shared by at least two distinct identifiers, as-is case
distinct, and an anagram identifier is a distinct identifier in such
a group): total/distinct identifiers, anagram occurrence count,
distinct anagram count, sorted distinct anagram identifier list,
anagram group count, largest anagram group size, non-anagram
occurrence count, full distribution by anagram group size per
identifier occurrence (0 for non-anagram), full mapping of anagram
signature to sorted distinct identifier list for groups of size >= 2,
first/last identifiers, a SHA-256 digest of the ordered identifier
stream, and documented ``identifier-anagram`` anchors in repo
Markdown docs (exact empty set; no occurrence).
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
EXPECTED_ANAGRAM_COUNT = 57
EXPECTED_ANAGRAM_DISTINCT = 10
EXPECTED_ANAGRAMS_SORTED = ['Match', 'Path', 'Report', '__doc__', '__name__', 'doc', 'match', 'name', 'path', 'report']
EXPECTED_GROUP_COUNT = 5
EXPECTED_LARGEST_GROUP = 2
EXPECTED_NON_ANAGRAM = 485
EXPECTED_BY_GROUP_SIZE = {0: 485, 2: 57}
EXPECTED_MAPPING = {'achmt': ['Match', 'match'], 'aemn': ['__name__', 'name'], 'ahpt': ['Path', 'path'], 'cdo': ['__doc__', 'doc'], 'eoprrt': ['Report', 'report']}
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


def signature(identifier):
    return "".join(sorted(
        ch.lower() for ch in identifier
        if ch.isascii() and ch.isalpha()))


def anagram_mapping(ids):
    groups = {}
    for x in set(ids):
        groups.setdefault(signature(x), []).append(x)
    return {s: sorted(v) for s, v in sorted(groups.items())
             if len(v) >= 2}


def anagram_ids(ids):
    mapping = anagram_mapping(ids)
    aset = {x for v in mapping.values() for x in v}
    return [x for x in ids if x in aset]


def group_size_of(ids):
    mapping = anagram_mapping(ids)
    return {x: len(v) for v in mapping.values() for x in v}


def doc_texts():
    return [p.read_text(errors="replace")
            for p in sorted(REPO.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"config_check identifier-anagram", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-anagram", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_config_check_identifier_anagram_total_distinct_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_config_check_identifier_anagram_counts_exact():
    occ = anagram_ids(identifier_stream())
    assert len(occ) == EXPECTED_ANAGRAM_COUNT
    assert len(set(occ)) == EXPECTED_ANAGRAM_DISTINCT
    assert EXPECTED_ANAGRAM_COUNT + EXPECTED_NON_ANAGRAM \
        == EXPECTED_TOTAL


def test_config_check_identifier_anagram_sorted_list_exact():
    assert sorted(set(anagram_ids(identifier_stream()))) \
        == EXPECTED_ANAGRAMS_SORTED
    assert len(EXPECTED_ANAGRAMS_SORTED) == EXPECTED_ANAGRAM_DISTINCT
    assert EXPECTED_ANAGRAMS_SORTED == sorted(
        x for v in EXPECTED_MAPPING.values() for x in v)


def test_config_check_identifier_anagram_groups_exact():
    mapping = anagram_mapping(identifier_stream())
    assert len(mapping) == EXPECTED_GROUP_COUNT
    assert max((len(v) for v in mapping.values()), default=0) \
        == EXPECTED_LARGEST_GROUP
    assert EXPECTED_TOTAL - EXPECTED_ANAGRAM_COUNT \
        == EXPECTED_NON_ANAGRAM


def test_config_check_identifier_anagram_mapping_exact():
    assert anagram_mapping(identifier_stream()) == EXPECTED_MAPPING
    assert all(len(v) >= 2 and v == sorted(v)
               for v in EXPECTED_MAPPING.values())
    assert all(signature(x) == s
               for s, v in EXPECTED_MAPPING.items() for x in v)


def test_config_check_identifier_anagram_distribution_exact():
    ids = identifier_stream()
    sizes = group_size_of(ids)
    assert dict(sorted(Counter(
        sizes.get(x, 0) for x in ids).items())) \
        == EXPECTED_BY_GROUP_SIZE
    assert sum(EXPECTED_BY_GROUP_SIZE.values()) == EXPECTED_TOTAL
    assert EXPECTED_BY_GROUP_SIZE.get(0, 0) == EXPECTED_NON_ANAGRAM


def test_config_check_identifier_anagram_probes():
    assert signature("Listen") == signature("silent") == "eilnst"
    assert signature("a_b1") == "ab"
    assert signature("BA") == "ab"
    assert signature("_123") == ""
    assert anagram_mapping(["Ab", "aB", "ba", "xy"]) == \
        {"ab": ["Ab", "aB", "ba"]}
    assert anagram_mapping(["abc", "abd"]) == {}
    assert anagram_ids(["listen", "silent", "listen", "zz"]) == \
        ["listen", "silent", "listen"]


def test_config_check_identifier_anagram_first_last_digest_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256


def test_config_check_doc_identifier_anagram_anchors_empty():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
