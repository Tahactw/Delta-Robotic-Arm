"""Static parity contract (#4364): scripts/closure_report.py identifier-consonant-cluster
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
SCRIPT = ROOT / "scripts" / "closure_report.py"
CONSONANTS = set("bcdfghjklmnpqrstvwxyzBCDFGHJKLMNPQRSTVWXYZ")

EXPECTED_TOTAL = 345
EXPECTED_DISTINCT = 102
EXPECTED_CONSONANT_CLUSTER_COUNT = 250
EXPECTED_CONSONANT_CLUSTER_DISTINCT = 72
EXPECTED_CONSONANT_CLUSTERS_SORTED = ['ArgumentParser', 'COLUMN', 'DictReader', 'OSError', 'ValueError', 'abs', 'abspath', 'action', 'add_argument', 'append', 'argparse', 'args', 'argv', 'chunk', 'count', 'csv', 'default', 'default_paths', 'description', 'dict', 'digest', 'digests', 'dirname', 'encoding', 'exc', 'fail_mm', 'fieldnames', 'file_digest', 'float', 'floor', 'format', 'glob', 'group', 'handle', 'hashlib', 'help', 'hexdigest', 'high', 'int', 'items', 'list', 'match', 'math', 'md5', 'nargs', 'newline', 'ordered', 'parse_args', 'parser', 'path', 'paths', 'pattern', 'pct', 'percentile', 'print', 'rank', 'read_closure', 'report', 'search', 'self_test', 'sorted', 'stats', 'stderr', 'str', 'strip', 'summarize', 'sys', 'thresholds', 'type', 'update', 'warn_mm', 'worst']
EXPECTED_TOTAL_CLUSTERS = 322
EXPECTED_LONGEST_RUN = 3
EXPECTED_NON_CONSONANT_CLUSTER = 95
EXPECTED_BY_MAX_RUN = {1: 95, 2: 177, 3: 73}
EXPECTED_BY_CLUSTER = {'MN': 6, 'bs': 3, 'bsp': 1, 'ch': 2, 'cl': 2, 'csv': 2, 'ct': 4, 'ctR': 1, 'dd': 4, 'fl': 12, 'gh': 3, 'gl': 2, 'gr': 1, 'ldn': 3, 'lds': 7, 'lf': 3, 'lp': 1, 'lt': 4, 'md': 1, 'mm': 13, 'ms': 1, 'nc': 1, 'nd': 1, 'ndl': 4, 'ng': 1, 'nk': 7, 'nt': 23, 'ntP': 1, 'pct': 2, 'pd': 1, 'pp': 1, 'pr': 10, 'pt': 1, 'rc': 2, 'rch': 1, 'rd': 8, 'rg': 5, 'rgp': 1, 'rgs': 7, 'rgv': 2, 'rm': 1, 'rn': 6, 'rr': 7, 'rs': 9, 'rst': 6, 'rt': 5, 'scr': 1, 'sh': 7, 'shl': 1, 'st': 35, 'std': 2, 'str': 13, 'sts': 3, 'sys': 3, 'tch': 3, 'th': 29, 'thr': 7, 'ths': 7, 'ts': 15, 'tt': 2, 'typ': 2, 'wl': 1, 'xc': 1, 'xd': 1}
EXPECTED_FIRST = 'COLUMN'
EXPECTED_LAST = 'main'
EXPECTED_STREAM_SHA256 = "6f0aba7c9bdaed5893f805c4c0391a23101233eadb82e43a4edea870c0c37dc1"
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
        out += re.findall(r"closure_report identifier-consonant-cluster", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-consonant-cluster", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_closure_report_identifier_consonant_cluster_total_distinct_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_closure_report_identifier_consonant_cluster_counts_exact():
    cc = consonant_cluster_ids()
    assert len(cc) == EXPECTED_CONSONANT_CLUSTER_COUNT
    assert len(set(cc)) == EXPECTED_CONSONANT_CLUSTER_DISTINCT
    assert EXPECTED_CONSONANT_CLUSTER_COUNT \
        + EXPECTED_NON_CONSONANT_CLUSTER == EXPECTED_TOTAL


def test_closure_report_identifier_consonant_cluster_sorted_list_exact():
    assert sorted(set(consonant_cluster_ids())) \
        == EXPECTED_CONSONANT_CLUSTERS_SORTED
    assert len(EXPECTED_CONSONANT_CLUSTERS_SORTED) \
        == EXPECTED_CONSONANT_CLUSTER_DISTINCT
    assert all(is_consonant_cluster(x)
               for x in EXPECTED_CONSONANT_CLUSTERS_SORTED)


def test_closure_report_identifier_consonant_cluster_longest_and_non_exact():
    ids = identifier_stream()
    assert max((max_consonant_run(x) for x in ids), default=0) \
        == EXPECTED_LONGEST_RUN
    assert EXPECTED_TOTAL - len(consonant_cluster_ids()) \
        == EXPECTED_NON_CONSONANT_CLUSTER
    assert sum(len(consonant_clusters(x)) for x in ids) \
        == EXPECTED_TOTAL_CLUSTERS


def test_closure_report_identifier_consonant_cluster_distributions_exact():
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


def test_closure_report_identifier_consonant_cluster_probes():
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


def test_closure_report_identifier_consonant_cluster_first_last_digest_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256


def test_closure_report_doc_identifier_consonant_cluster_anchors_empty():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
