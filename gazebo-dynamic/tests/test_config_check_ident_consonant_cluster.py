"""Static parity contract (#4365): scripts/config_check.py identifier-consonant-cluster
distribution/consonant-clusters vs documented identifier-consonant-cluster anchors.

Pins exact ast.parse identifier stats (identifiers are ast.Name.id,
ast.arg.arg, FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr and ast.keyword.arg when non-None, every occurrence;
consonants are exactly ASCII letters except ``aeiouAEIOU`` (``y``/``Y``
counts as a consonant; digits and ``_`` break runs); a consonant
cluster is a maximal contiguous run of consonants with length >= 2, and a
consonant-cluster identifier contains at least one such cluster):
total/distinct identifiers, consonant-cluster occurrence count, distinct
consonant-cluster count, sorted distinct consonant-cluster list, total cluster
count across occurrences, longest consonant-run length, non-consonant-cluster
occurrence count, full distribution by maximum consonant-run length per
identifier occurrence (over all occurrences, 0 included), full
distribution by cluster string as-is case across occurrences, first/last
identifiers, a SHA-256 digest of the ordered identifier stream, and
documented ``identifier-consonant-cluster`` anchors in repo Markdown docs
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
CONSONANTS = set("bcdfghjklmnpqrstvwxyzBCDFGHJKLMNPQRSTVWXYZ")

EXPECTED_TOTAL = 542
EXPECTED_DISTINCT = 132
EXPECTED_CONSONANT_CLUSTER_COUNT = 441
EXPECTED_CONSONANT_CLUSTER_DISTINCT = 98
EXPECTED_CONSONANT_CLUSTERS_SORTED = ['ArgumentParser', 'Exception', 'Match', 'OSError', 'ParseError', 'Path', 'Report', 'ValueError', 'abs', 'action', 'add', 'add_argument', 'all', 'append', 'argparse', 'args', 'argv', 'belt', 'belt_default', 'belt_mm', 'book_seeds', 'bounds', 'caps', 'check', 'checks', 'close', 'dataclass', 'default', 'default_factory', 'defaults', 'description', 'dict', 'doc_seeds', 'dumps', 'efforts', 'encoding', 'ensure_ascii', 'exc', 'field', 'findtext', 'flags', 'float', 'floats', 'fromstring', 'group', 'help', 'high', 'indent', 'int', 'isfinite', 'json', 'list', 'match', 'math', 'object', 'overrides', 'parent', 'parse_args', 'parse_readme', 'parse_run_sh', 'parse_runbook', 'parse_world', 'parser', 'path', 'pattern', 'plugin', 'print', 'property', 'read_text', 'readme', 'report', 'resolve', 'run_checks', 'run_sh', 'runbook', 'sdf', 'sdf_seeds', 'search', 'search_one', 'seed_default', 'seeds_match', 'self', 'sorted', 'splitlines', 'status', 'str', 'strict', 'strip', 'suction', 'sys', 'text', 'torque', 'track_bounds', 'tuple', 'type', 'warnings', 'what', 'world']
EXPECTED_TOTAL_CLUSTERS = 558
EXPECTED_LONGEST_RUN = 4
EXPECTED_NON_CONSONANT_CLUSTER = 101
EXPECTED_BY_MAX_RUN = {0: 5, 1: 96, 2: 325, 3: 115, 4: 1}
EXPECTED_BY_CLUSTER = {'bj': 3, 'bs': 1, 'ch': 12, 'ck': 7, 'cks': 8, 'cl': 6, 'ct': 19, 'dd': 24, 'dm': 5, 'ds': 19, 'ff': 5, 'fl': 28, 'fr': 1, 'gh': 3, 'gr': 11, 'gs': 2, 'js': 4, 'ld': 1, 'lf': 6, 'll': 3, 'lp': 3, 'lt': 34, 'lts': 3, 'lv': 1, 'mm': 2, 'mps': 2, 'mstr': 1, 'nb': 5, 'nc': 1, 'nd': 3, 'nds': 9, 'ndt': 2, 'ng': 2, 'ngs': 4, 'ns': 1, 'nt': 29, 'ntP': 1, 'pl': 6, 'pp': 2, 'pr': 7, 'ps': 5, 'pt': 2, 'rch': 10, 'rg': 8, 'rgp': 1, 'rgs': 10, 'rgv': 2, 'rld': 5, 'rn': 6, 'rq': 6, 'rr': 18, 'rs': 29, 'rt': 33, 'rts': 5, 'rty': 2, 'ry': 1, 'sc': 1, 'scr': 1, 'sdf': 10, 'sf': 1, 'sh': 5, 'spl': 1, 'ss': 1, 'st': 10, 'str': 23, 'sys': 1, 'tch': 10, 'th': 13, 'tl': 1, 'tr': 3, 'ts': 4, 'tt': 2, 'typ': 5, 'wh': 2, 'xc': 8, 'xt': 27}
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


def consonant_runs(identifier):
    runs, cur = [], ""
    for ch in identifier:
        if ch in CONSONANTS:
            cur += ch
        elif cur:
            runs.append(cur)
            cur = ""
    if cur:
        runs.append(cur)
    return runs


def consonant_clusters(identifier):
    return [r for r in consonant_runs(identifier) if len(r) >= 2]


def is_consonant_cluster(identifier):
    return bool(consonant_clusters(identifier))


def consonant_cluster_ids():
    return [x for x in identifier_stream() if is_consonant_cluster(x)]


def max_consonant_run(identifier):
    return max((len(r) for r in consonant_runs(identifier)), default=0)


def doc_texts():
    return [p.read_text(errors="replace")
            for p in sorted(REPO.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"config_check identifier-consonant-cluster", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-consonant-cluster", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_config_check_identifier_consonant_cluster_total_distinct_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_config_check_identifier_consonant_cluster_counts_exact():
    cc = consonant_cluster_ids()
    assert len(cc) == EXPECTED_CONSONANT_CLUSTER_COUNT
    assert len(set(cc)) == EXPECTED_CONSONANT_CLUSTER_DISTINCT
    assert EXPECTED_CONSONANT_CLUSTER_COUNT \
        + EXPECTED_NON_CONSONANT_CLUSTER == EXPECTED_TOTAL


def test_config_check_identifier_consonant_cluster_sorted_list_exact():
    assert sorted(set(consonant_cluster_ids())) \
        == EXPECTED_CONSONANT_CLUSTERS_SORTED
    assert len(EXPECTED_CONSONANT_CLUSTERS_SORTED) \
        == EXPECTED_CONSONANT_CLUSTER_DISTINCT
    assert all(is_consonant_cluster(x)
               for x in EXPECTED_CONSONANT_CLUSTERS_SORTED)


def test_config_check_identifier_consonant_cluster_longest_and_non_exact():
    ids = identifier_stream()
    assert max((max_consonant_run(x) for x in ids), default=0) \
        == EXPECTED_LONGEST_RUN
    assert EXPECTED_TOTAL - len(consonant_cluster_ids()) \
        == EXPECTED_NON_CONSONANT_CLUSTER
    assert sum(len(consonant_clusters(x)) for x in ids) \
        == EXPECTED_TOTAL_CLUSTERS


def test_config_check_identifier_consonant_cluster_distributions_exact():
    ids = identifier_stream()
    assert dict(sorted(Counter(
        max_consonant_run(x) for x in ids).items())) \
        == EXPECTED_BY_MAX_RUN
    assert sum(EXPECTED_BY_MAX_RUN.values()) == EXPECTED_TOTAL
    assert dict(sorted(Counter(
        cluster for x in ids
        for cluster in consonant_clusters(x)).items())) \
        == EXPECTED_BY_CLUSTER
    assert sum(EXPECTED_BY_CLUSTER.values()) \
        == EXPECTED_TOTAL_CLUSTERS


def test_config_check_identifier_consonant_cluster_probes():
    assert consonant_clusters("str") == ["str"]
    assert consonant_clusters("strength") == ["str", "ngth"]
    assert consonant_clusters("BCDFG") == ["BCDFG"]
    assert consonant_clusters("xyz") == ["xyz"]
    assert consonant_clusters("rhythm") == ["rhythm"]
    assert consonant_clusters("a1bc") == ["bc"]
    assert consonant_clusters("a_bc") == ["bc"]
    assert max_consonant_run("strength") == 4
    assert max_consonant_run("queue") == 1
    assert not is_consonant_cluster("y")
    assert not is_consonant_cluster("aeiou")
    assert not is_consonant_cluster("banana")


def test_config_check_identifier_consonant_cluster_first_last_digest_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256


def test_config_check_doc_identifier_consonant_cluster_anchors_empty():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
