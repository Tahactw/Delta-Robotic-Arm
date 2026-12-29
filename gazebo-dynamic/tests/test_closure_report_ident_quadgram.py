"""Static parity contract (#4244): scripts/closure_report.py identifier-quadgram
distribution/4-grams vs documented identifier-quadgram anchors.

Pins exact ast.parse identifier stats (identifiers are ast.Name.id,
ast.arg.arg, FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr and ast.keyword.arg when non-None, every occurrence;
identifier-quadgrams are all overlapping length-4 substrings of each
identifier, as-is case, identifiers shorter than 4 characters contribute
none): total/distinct identifiers, total/distinct quadgrams, maximum
quadgram frequency, identifiers with no quadgram, the full
quadgram->count distribution, first/last identifiers, a SHA-256 digest
of the ordered identifier stream, and documented ``identifier-quadgram``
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
SCRIPT = ROOT / "scripts" / "closure_report.py"

EXPECTED_TOTAL = 345
EXPECTED_DISTINCT = 102
EXPECTED_TOTAL_QUADGRAMS = 855
EXPECTED_DISTINCT_QUADGRAMS = 241
EXPECTED_MAX_QUADGRAM_FREQ = 34
EXPECTED_NO_QUADGRAM = 65
EXPECTED_QUADGRAM_COUNTS = {'Argu': 1, 'COLU': 6, 'Dict': 1, 'Erro': 5, 'LUMN': 6, 'OLUM': 6, 'OSEr': 1, 'Pars': 1, 'Read': 1, 'SErr': 1, 'Valu': 4, '__do': 1, '__fi': 1, '__na': 1, '_arg': 5, '_clo': 2, '_dig': 2, '_doc': 1, '_fil': 1, '_lab': 4, '_nam': 1, '_pat': 2, '_tes': 3, 'abel': 4, 'absp': 1, 'acti': 1, 'ad_c': 2, 'add_': 4, 'ader': 9, 'ail_': 7, 'alue': 22, 'ame_': 1, 'ames': 3, 'andl': 4, 'appe': 1, 'arch': 1, 'argp': 1, 'args': 7, 'argu': 4, 'argv': 2, 'ariz': 3, 'arn_': 3, 'arse': 9, 'asen': 5, 'ashl': 1, 'atch': 3, 'aths': 7, 'atte': 2, 'ault': 4, 'base': 5, 'bspa': 1, 'ceil': 1, 'cent': 2, 'chun': 2, 'clos': 2, 'codi': 1, 'coun': 3, 'crip': 1, 'ctRe': 1, 'ctio': 1, 'd_ar': 4, 'd_cl': 2, 'd_la': 4, 'date': 1, 'dd_a': 4, 'defa': 4, 'dere': 8, 'derr': 2, 'desc': 1, 'dict': 3, 'dige': 13, 'ding': 1, 'dirn': 1, 'dnam': 3, 'doc_': 1, 'eErr': 4, 'e_ar': 1, 'e_di': 2, 'ead_': 2, 'eade': 9, 'earc': 1, 'ed_l': 4, 'eed_': 4, 'efau': 4, 'eldn': 3, 'elf_': 3, 'enam': 5, 'enco': 1, 'entP': 1, 'enti': 2, 'epor': 2, 'erce': 2, 'ered': 8, 'escr': 1, 'esho': 7, 'ests': 3, 'ewli': 1, 'exdi': 1, 'exit': 1, 'f_te': 3, 'fail': 7, 'faul': 4, 'fiel': 3, 'file': 5, 'floa': 11, 'floo': 1, 'form': 1, 'gest': 13, 'glob': 2, 'gpar': 1, 'grou': 1, 'gume': 5, 'hand': 4, 'hash': 1, 'head': 3, 'help': 1, 'here': 2, 'hexd': 1, 'high': 3, 'hlib': 1, 'hold': 7, 'hres': 7, 'hunk': 2, 'ictR': 1, 'ield': 3, 'iges': 13, 'il_m': 7, 'ile_': 3, 'ipti': 1, 'irna': 1, 'item': 1, 'iter': 1, 'join': 1, 'l_mm': 7, 'labe': 4, 'ldna': 3, 'le__': 1, 'le_d': 2, 'lf_t': 3, 'line': 4, 'list': 7, 'loat': 11, 'loor': 1, 'losu': 2, 'lt_p': 2, 'lueE': 4, 'lues': 18, 'main': 2, 'mari': 3, 'matc': 3, 'math': 2, 'me__': 1, 'ment': 5, 'mmar': 3, 'n_mm': 3, 'name': 10, 'narg': 1, 'ncod': 1, 'ndle': 4, 'newl': 1, 'ntPa': 1, 'ntil': 2, 'oc__': 1, 'odin': 1, 'olds': 7, 'open': 2, 'orde': 8, 'orma': 1, 'orst': 6, 'orte': 3, 'osur': 2, 'ount': 3, 'pars': 8, 'path': 34, 'patt': 2, 'pdat': 1, 'pend': 1, 'perc': 2, 'port': 2, 'ppen': 1, 'prin': 10, 'ptio': 1, 'rank': 5, 'rcen': 2, 'rder': 8, 'read': 8, 'repo': 2, 'resh': 7, 'rgpa': 1, 'rgum': 5, 'rint': 10, 'ript': 1, 'rize': 3, 'rmat': 1, 'rn_m': 3, 'rnam': 1, 'roup': 1, 'rror': 5, 'rse_': 1, 'rser': 7, 'rted': 3, 'scri': 1, 'se_a': 1, 'sear': 1, 'seed': 4, 'seen': 4, 'self': 3, 'sena': 5, 'shli': 1, 'shol': 7, 'sort': 3, 'spat': 1, 'stat': 15, 'stde': 2, 'stri': 1, 'summ': 3, 'sure': 2, 'tPar': 1, 'tRea': 1, 't_pa': 2, 'tats': 15, 'tder': 2, 'tems': 1, 'tern': 2, 'test': 3, 'thre': 7, 'tile': 2, 'tion': 2, 'trip': 1, 'tter': 2, 'type': 2, 'ueEr': 4, 'ult_': 2, 'umen': 5, 'umma': 3, 'upda': 1, 'valu': 18, 'warn': 3, 'wlin': 1, 'wors': 6, 'xdig': 1}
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


def quadgrams(identifier):
    return [identifier[i:i + 4] for i in range(len(identifier) - 3)]


def all_quadgrams():
    out = []
    for identifier in identifier_stream():
        out += quadgrams(identifier)
    return out


def doc_texts():
    return [p.read_text(errors="replace")
            for p in sorted(REPO.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(r"closure_report identifier-quadgram", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-quadgram", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_closure_report_identifier_quadgram_total_distinct_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_closure_report_identifier_quadgram_totals_exact():
    quads = all_quadgrams()
    counts = Counter(quads)
    assert len(quads) == EXPECTED_TOTAL_QUADGRAMS
    assert len(counts) == EXPECTED_DISTINCT_QUADGRAMS
    assert max(counts.values()) == EXPECTED_MAX_QUADGRAM_FREQ
    assert len(EXPECTED_QUADGRAM_COUNTS) == EXPECTED_DISTINCT_QUADGRAMS
    assert max(EXPECTED_QUADGRAM_COUNTS.values()) \
        == EXPECTED_MAX_QUADGRAM_FREQ


def test_closure_report_identifier_quadgram_no_quadgram_exact():
    ids = identifier_stream()
    assert sum(1 for x in ids if len(x) < 4) == EXPECTED_NO_QUADGRAM
    assert sum(1 for x in ids if not quadgrams(x)) == EXPECTED_NO_QUADGRAM


def test_closure_report_identifier_quadgram_distribution_exact():
    assert dict(sorted(Counter(all_quadgrams()).items())) \
        == EXPECTED_QUADGRAM_COUNTS
    assert sum(EXPECTED_QUADGRAM_COUNTS.values()) \
        == EXPECTED_TOTAL_QUADGRAMS
    assert all(len(key) == 4 for key in EXPECTED_QUADGRAM_COUNTS)
    assert all(value > 0 for value in EXPECTED_QUADGRAM_COUNTS.values())


def test_closure_report_identifier_quadgram_probes():
    assert quadgrams("abcdef") == ["abcd", "bcde", "cdef"]
    assert quadgrams("abcd") == ["abcd"]
    assert quadgrams("abc") == []
    assert quadgrams("") == []
    assert quadgrams("AbCdEf") == ["AbCd", "bCdE", "CdEf"]
    assert quadgrams("a_b_c") == ["a_b_", "_b_c"]


def test_closure_report_identifier_quadgram_first_last_and_digest_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256


def test_closure_report_doc_identifier_quadgram_anchors_empty():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
