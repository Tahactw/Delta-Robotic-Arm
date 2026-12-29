"""Static parity contract (#4363): scripts/analyze_results.py identifier-consonant-cluster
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
SCRIPT = ROOT / "scripts" / "analyze_results.py"
CONSONANTS = set("bcdfghjklmnpqrstvwxyzBCDFGHJKLMNPQRSTVWXYZ")

EXPECTED_TOTAL = 1166
EXPECTED_DISTINCT = 185
EXPECTED_CONSONANT_CLUSTER_COUNT = 754
EXPECTED_CONSONANT_CLUSTER_DISTINCT = 133
EXPECTED_CONSONANT_CLUSTERS_SORTED = ['ArgumentParser', 'EVENT_FIELDS', 'EXPECTED_COLORS', 'FINAL_FIELDS', 'FileReport', 'IGNORECASE', 'Iterable', 'JSONDecodeError', 'OSError', 'Optional', 'Path', 'REQUIRED_FIELDS', 'Sequence', 'SystemExit', 'ValueError', 'absolute', 'action', 'add', 'add_argument', 'aggregate', 'all', 'analyze_file', 'any', 'append', 'argparse', 'args', 'argv', 'asdict', 'belt', 'build_parser', 'by_seed', 'candidates', 'cell', 'cells', 'colno', 'compile', 'correct', 'counts', 'cube_index', 'cwd', 'dataclass', 'default_factory', 'deficient', 'description', 'dict', 'digest', 'directory', 'discover_inputs', 'dumps', 'duplicate_of', 'encoding', 'entry', 'error', 'errors', 'event', 'event_colors', 'events', 'exc', 'expanduser', 'expected_color', 'extend', 'field', 'final_entries', 'final_in_correct_box', 'float', 'fmt', 'found', 'glob', 'glob_module', 'group', 'hashlib', 'headers', 'help', 'hexdigest', 'indent', 'index', 'inputs', 'int', 'is_int', 'is_number', 'isfinite', 'isinstance', 'items', 'json', 'list', 'ljust', 'loads', 'mark_duplicates', 'match', 'matches', 'math', 'message', 'msg', 'nargs', 'object', 'parent', 'parse_args', 'parse_filename_seed', 'parser', 'path', 'paths', 'payload', 'print', 'property', 'range', 'read_bytes', 'read_text', 'render_text', 'report', 'reports', 'resolve', 'resolved', 'rows', 'rstrip', 'script_dir', 'search', 'self', 'setattr', 'setdefault', 'sha256', 'sorted', 'status', 'stderr', 'str', 'strict_warnings', 'summary', 'sys', 'total_counted', 'type', 'verified_percent', 'warn', 'warnings', 'widths']
EXPECTED_TOTAL_CLUSTERS = 900
EXPECTED_LONGEST_RUN = 4
EXPECTED_NON_CONSONANT_CLUSTER = 412
EXPECTED_BY_MAX_RUN = {0: 6, 1: 406, 2: 566, 3: 175, 4: 13}
EXPECTED_BY_CLUSTER = {'CT': 9, 'GN': 2, 'JS': 1, 'LDS': 7, 'ND': 1, 'NT': 2, 'RS': 9, 'Syst': 1, 'XP': 9, 'bj': 4, 'bl': 1, 'bs': 1, 'by': 3, 'byt': 1, 'cl': 1, 'ct': 37, 'cwd': 2, 'dd': 11, 'ds': 1, 'dths': 3, 'fl': 10, 'fmt': 12, 'ggr': 3, 'gl': 4, 'gr': 7, 'js': 4, 'ld': 5, 'lf': 2, 'lj': 1, 'll': 3, 'lls': 2, 'ln': 1, 'lp': 3, 'lt': 6, 'lv': 6, 'lyz': 2, 'mb': 6, 'mm': 9, 'mp': 2, 'mps': 1, 'ms': 3, 'msg': 1, 'nc': 19, 'nd': 37, 'ng': 2, 'ngs': 5, 'np': 6, 'nst': 14, 'nt': 73, 'ntP': 2, 'ntr': 5, 'ntry': 8, 'nts': 26, 'ny': 2, 'pl': 9, 'pp': 11, 'pr': 4, 'pt': 18, 'rc': 3, 'rch': 1, 'rg': 5, 'rgp': 2, 'rgs': 6, 'rgv': 3, 'rk': 2, 'rn': 8, 'rr': 62, 'rs': 30, 'rstr': 1, 'rt': 132, 'rts': 19, 'rty': 1, 'ry': 15, 'sc': 2, 'scr': 3, 'sd': 1, 'sf': 1, 'sh': 1, 'shl': 1, 'ss': 5, 'st': 22, 'std': 1, 'str': 23, 'sys': 1, 'tch': 22, 'td': 1, 'th': 48, 'ths': 3, 'ts': 6, 'ttr': 1, 'typ': 6, 'ws': 5, 'xc': 4, 'xd': 1, 'xp': 6, 'xt': 4, 'yl': 2}
EXPECTED_FIRST = 'REQUIRED_FIELDS'
EXPECTED_LAST = 'main'
EXPECTED_STREAM_SHA256 = "ffe1ff6bcb67ed7dbe34173e84f14ecdc1c2c349cee5aae2abdea78f879c3259"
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
        out += re.findall(r"analyze_results identifier-consonant-cluster", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-consonant-cluster", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_analyze_results_identifier_consonant_cluster_total_distinct_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_analyze_results_identifier_consonant_cluster_counts_exact():
    cc = consonant_cluster_ids()
    assert len(cc) == EXPECTED_CONSONANT_CLUSTER_COUNT
    assert len(set(cc)) == EXPECTED_CONSONANT_CLUSTER_DISTINCT
    assert EXPECTED_CONSONANT_CLUSTER_COUNT \
        + EXPECTED_NON_CONSONANT_CLUSTER == EXPECTED_TOTAL


def test_analyze_results_identifier_consonant_cluster_sorted_list_exact():
    assert sorted(set(consonant_cluster_ids())) \
        == EXPECTED_CONSONANT_CLUSTERS_SORTED
    assert len(EXPECTED_CONSONANT_CLUSTERS_SORTED) \
        == EXPECTED_CONSONANT_CLUSTER_DISTINCT
    assert all(is_consonant_cluster(x)
               for x in EXPECTED_CONSONANT_CLUSTERS_SORTED)


def test_analyze_results_identifier_consonant_cluster_longest_and_non_exact():
    ids = identifier_stream()
    assert max((max_consonant_run(x) for x in ids), default=0) \
        == EXPECTED_LONGEST_RUN
    assert EXPECTED_TOTAL - len(consonant_cluster_ids()) \
        == EXPECTED_NON_CONSONANT_CLUSTER
    assert sum(len(consonant_clusters(x)) for x in ids) \
        == EXPECTED_TOTAL_CLUSTERS


def test_analyze_results_identifier_consonant_cluster_distributions_exact():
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


def test_analyze_results_identifier_consonant_cluster_probes():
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


def test_analyze_results_identifier_consonant_cluster_first_last_digest_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256


def test_analyze_results_doc_identifier_consonant_cluster_anchors_empty():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
