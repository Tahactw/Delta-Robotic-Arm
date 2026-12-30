"""Static parity contract (#4335): scripts/config_check.py identifier-vowel-cluster
distribution/vowel-clusters vs documented identifier-vowel-cluster anchors.

Pins exact ast.parse identifier stats (identifiers are ast.Name.id,
ast.arg.arg, FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr and ast.keyword.arg when non-None, every occurrence;
vowels are exactly ``aeiouAEIOU`` and ``y`` is not a vowel; a vowel
cluster is a maximal contiguous run of vowels with length >= 2, and a
vowel-cluster identifier contains at least one such cluster):
total/distinct identifiers, vowel-cluster occurrence count, distinct
vowel-cluster count, sorted distinct vowel-cluster list, total cluster
count across occurrences, longest vowel-run length, non-vowel-cluster
occurrence count, full distribution by maximum vowel-run length per
identifier occurrence (over all occurrences, 0 included), full
distribution by cluster string as-is case across occurrences, first/last
identifiers, a SHA-256 digest of the ordered identifier stream, and
documented ``identifier-vowel-cluster`` anchors in repo Markdown docs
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
VOWELS = set("aeiouAEIOU")

EXPECTED_TOTAL = 542
EXPECTED_DISTINCT = 132
EXPECTED_VOWEL_CLUSTER_COUNT = 184
EXPECTED_VOWEL_CLUSTER_DISTINCT = 41
EXPECTED_VOWEL_CLUSTERS_SORTED = ['Exception', 'ParseError', 'ValueError', 'action', 'belt_default', 'book', 'book_seeds', 'bool', 'bounds', 'default', 'default_factory', 'defaults', 'description', 'detail', 'doc_seeds', 'ensure_ascii', 'failed', 'failures', 'field', 'float', 'floats', 'group', 'main', 'parse_readme', 'parse_runbook', 'read_text', 'readme', 'root', 'runbook', 'sdf_seeds', 'search', 'search_one', 'seed', 'seed_default', 'seed_values', 'seeds_match', 'suction', 'torque', 'track_bounds', 'value', 'values']
EXPECTED_TOTAL_CLUSTERS = 197
EXPECTED_LONGEST_RUN = 3
EXPECTED_NON_VOWEL_CLUSTER = 358
EXPECTED_BY_MAX_RUN = {0: 37, 1: 321, 2: 183, 3: 1}
EXPECTED_BY_CLUSTER = {'ai': 12, 'au': 25, 'eE': 9, 'ea': 21, 'ee': 31, 'ie': 1, 'ii': 1, 'io': 11, 'oa': 26, 'oo': 25, 'ou': 20, 'ue': 14, 'ueE': 1}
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


def vowel_runs(identifier):
    runs, cur = [], ""
    for ch in identifier:
        if ch in VOWELS:
            cur += ch
        elif cur:
            runs.append(cur)
            cur = ""
    if cur:
        runs.append(cur)
    return runs


def vowel_clusters(identifier):
    return [r for r in vowel_runs(identifier) if len(r) >= 2]


def is_vowel_cluster(identifier):
    return bool(vowel_clusters(identifier))


def vowel_cluster_ids():
    return [x for x in identifier_stream() if is_vowel_cluster(x)]


def max_vowel_run(identifier):
    return max((len(r) for r in vowel_runs(identifier)), default=0)


def doc_texts():
    return [p.read_text(errors="replace")
            for p in sorted(REPO.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"config_check identifier-vowel-cluster", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-vowel-cluster", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_config_check_identifier_vowel_cluster_total_distinct_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_config_check_identifier_vowel_cluster_counts_exact():
    vc = vowel_cluster_ids()
    assert len(vc) == EXPECTED_VOWEL_CLUSTER_COUNT
    assert len(set(vc)) == EXPECTED_VOWEL_CLUSTER_DISTINCT
    assert EXPECTED_VOWEL_CLUSTER_COUNT \
        + EXPECTED_NON_VOWEL_CLUSTER == EXPECTED_TOTAL


def test_config_check_identifier_vowel_cluster_sorted_list_exact():
    assert sorted(set(vowel_cluster_ids())) \
        == EXPECTED_VOWEL_CLUSTERS_SORTED
    assert len(EXPECTED_VOWEL_CLUSTERS_SORTED) \
        == EXPECTED_VOWEL_CLUSTER_DISTINCT
    assert all(is_vowel_cluster(x)
               for x in EXPECTED_VOWEL_CLUSTERS_SORTED)


def test_config_check_identifier_vowel_cluster_longest_and_non_exact():
    ids = identifier_stream()
    assert max((max_vowel_run(x) for x in ids), default=0) \
        == EXPECTED_LONGEST_RUN
    assert EXPECTED_TOTAL - len(vowel_cluster_ids()) \
        == EXPECTED_NON_VOWEL_CLUSTER
    assert sum(len(vowel_clusters(x)) for x in ids) \
        == EXPECTED_TOTAL_CLUSTERS


def test_config_check_identifier_vowel_cluster_distributions_exact():
    ids = identifier_stream()
    assert dict(sorted(Counter(
        max_vowel_run(x) for x in ids).items())) \
        == EXPECTED_BY_MAX_RUN
    assert sum(EXPECTED_BY_MAX_RUN.values()) == EXPECTED_TOTAL
    assert dict(sorted(Counter(
        cluster for x in ids
        for cluster in vowel_clusters(x)).items())) \
        == EXPECTED_BY_CLUSTER
    assert sum(EXPECTED_BY_CLUSTER.values()) \
        == EXPECTED_TOTAL_CLUSTERS


def test_config_check_identifier_vowel_cluster_probes():
    assert vowel_clusters("aeiou") == ["aeiou"]
    assert vowel_clusters("queue") == ["ueue"]
    assert vowel_clusters("AEIOU") == ["AEIOU"]
    assert vowel_clusters("aerial") == ["ae", "ia"]
    assert max_vowel_run("queue") == 4
    assert not is_vowel_cluster("y")
    assert not is_vowel_cluster("rhythm")
    assert not is_vowel_cluster("banana")
    assert not is_vowel_cluster("xyz")


def test_config_check_identifier_vowel_cluster_first_last_digest_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256


def test_config_check_doc_identifier_vowel_cluster_anchors_empty():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
