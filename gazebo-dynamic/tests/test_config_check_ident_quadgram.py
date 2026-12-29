"""Static parity contract (#4245): scripts/config_check.py identifier-quadgram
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
SCRIPT = ROOT / "scripts" / "config_check.py"

EXPECTED_TOTAL = 542
EXPECTED_DISTINCT = 132
EXPECTED_TOTAL_QUADGRAMS = 1495
EXPECTED_DISTINCT_QUADGRAMS = 306
EXPECTED_MAX_QUADGRAM_FREQ = 31
EXPECTED_NO_QUADGRAM = 118
EXPECTED_QUADGRAM_COUNTS = {'Argu': 1, 'Erro': 11, 'Exce': 1, 'Matc': 1, 'OSEr': 1, 'Pars': 10, 'Path': 9, 'Repo': 3, 'SErr': 1, 'Valu': 1, '__do': 1, '__fi': 1, '__na': 1, '_arg': 8, '_asc': 1, '_bou': 3, '_che': 2, '_def': 16, '_doc': 1, '_fac': 1, '_fil': 1, '_mat': 6, '_nam': 1, '_one': 9, '_rea': 2, '_run': 4, '_see': 13, '_tex': 6, '_val': 2, '_wor': 2, 'ack_': 3, 'acla': 1, 'acti': 2, 'acto': 1, 'ad_t': 6, 'add_': 7, 'adme': 5, 'aile': 4, 'ailu': 4, 'alue': 9, 'ame_': 1, 'appe': 2, 'arch': 10, 'aren': 2, 'argp': 1, 'args': 10, 'argu': 7, 'argv': 2, 'arni': 4, 'arse': 29, 'asci': 1, 'atac': 1, 'atch': 10, 'atte': 2, 'atus': 2, 'ault': 25, 'belt': 12, 'bjec': 3, 'book': 15, 'bool': 1, 'boun': 9, 'c_se': 5, 'caps': 5, 'cept': 1, 'ch_o': 9, 'chec': 12, 'ck_b': 3, 'clas': 1, 'clos': 5, 'codi': 1, 'crip': 1, 'ctio': 9, 'ctor': 1, 'd_ar': 7, 'd_de': 8, 'd_te': 6, 'd_va': 2, 'data': 1, 'dd_a': 7, 'defa': 25, 'dent': 1, 'desc': 1, 'deta': 2, 'df_s': 5, 'dict': 5, 'ding': 1, 'doc_': 6, 'ds_m': 6, 'dtex': 2, 'dump': 2, 'eErr': 10, 'e_ar': 1, 'e_as': 1, 'e_re': 2, 'e_ru': 4, 'e_wo': 2, 'ead_': 6, 'eadm': 5, 'earc': 10, 'ecks': 8, 'ed_d': 8, 'ed_v': 2, 'eds_': 6, 'eed_': 10, 'eeds': 19, 'efau': 25, 'effo': 5, 'elem': 5, 'elt_': 10, 'enco': 1, 'ensu': 1, 'entP': 1, 'epor': 30, 'epti': 1, 'erri': 7, 'erty': 2, 'escr': 1, 'esol': 1, 'etai': 2, 'exit': 1, 'f_se': 5, 'fact': 1, 'fail': 8, 'faul': 25, 'ffor': 5, 'fiel': 1, 'file': 1, 'find': 2, 'fini': 1, 'flag': 2, 'floa': 26, 'fort': 5, 'from': 1, 'gpar': 1, 'grou': 11, 'gume': 8, 'h_on': 9, 'heck': 12, 'help': 3, 'high': 3, 'ides': 7, 'ield': 1, 'ile_': 1, 'iled': 4, 'ilur': 4, 'inde': 1, 'indt': 2, 'ines': 1, 'ings': 4, 'init': 1, 'ipti': 1, 'isfi': 1, 'iter': 2, 'itli': 1, 'ject': 3, 'json': 4, 'k_bo': 3, 'k_se': 3, 'lags': 2, 'lass': 1, 'le__': 1, 'line': 1, 'list': 8, 'litl': 1, 'loat': 26, 'lose': 5, 'lt_d': 8, 'lt_f': 1, 'lt_m': 2, 'lueE': 1, 'lues': 5, 'lugi': 4, 'lure': 4, 'main': 2, 'matc': 9, 'math': 1, 'me__': 1, 'ment': 8, 'mstr': 1, 'n_ch': 2, 'n_sh': 5, 'name': 3, 'nboo': 5, 'ncod': 1, 'nden': 1, 'ndte': 2, 'ning': 4, 'nite': 1, 'nsur': 1, 'ntPa': 1, 'oats': 4, 'obje': 3, 'oc__': 1, 'oc_s': 5, 'odin': 1, 'ok_s': 3, 'olve': 1, 'omst': 1, 'ook_': 3, 'oper': 2, 'orld': 5, 'orqu': 6, 'orte': 3, 'orts': 5, 'ound': 9, 'over': 7, 'pare': 2, 'pars': 19, 'path': 3, 'patt': 2, 'pend': 2, 'pert': 2, 'plit': 1, 'plug': 4, 'port': 30, 'ppen': 2, 'prin': 5, 'prop': 2, 'ptio': 2, 'rack': 3, 'rch_': 9, 're_a': 1, 'read': 11, 'rent': 2, 'repo': 27, 'reso': 1, 'rgpa': 1, 'rgum': 8, 'rict': 1, 'ride': 7, 'ring': 1, 'rint': 5, 'ript': 1, 'rnin': 4, 'roms': 1, 'root': 9, 'rope': 2, 'roup': 11, 'rque': 6, 'rrid': 7, 'rror': 11, 'rseE': 9, 'rse_': 9, 'rser': 10, 'rted': 3, 'run_': 7, 'runb': 5, 's_ma': 6, 'scii': 1, 'scri': 1, 'sdf_': 5, 'seEr': 9, 'se_a': 1, 'se_r': 6, 'se_w': 2, 'sear': 10, 'seed': 31, 'self': 6, 'sfin': 1, 'solv': 1, 'sort': 3, 'spli': 1, 'stat': 2, 'stri': 3, 'suct': 7, 'sure': 1, 'tPar': 1, 't_de': 8, 't_fa': 1, 't_mm': 2, 'tacl': 1, 'tail': 2, 'tatu': 2, 'tern': 2, 'text': 27, 'tion': 11, 'tlin': 1, 'torq': 6, 'tory': 1, 'trac': 3, 'tric': 1, 'trin': 1, 'trip': 1, 'tter': 2, 'tupl': 2, 'type': 5, 'ucti': 7, 'ueEr': 1, 'ugin': 4, 'ult_': 1, 'ults': 3, 'umen': 8, 'umps': 2, 'un_c': 2, 'un_s': 5, 'unbo': 5, 'unds': 9, 'uple': 2, 'ure_': 1, 'ures': 4, 'valu': 8, 'verr': 7, 'warn': 4, 'what': 2, 'worl': 5, 'xcep': 1}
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
        out += re.findall(r"config_check identifier-quadgram", text,
                          flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(r"identifier-quadgram", t,
                               flags=re.IGNORECASE))
               for t in doc_texts())


def test_config_check_identifier_quadgram_total_distinct_exact():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_config_check_identifier_quadgram_totals_exact():
    quads = all_quadgrams()
    counts = Counter(quads)
    assert len(quads) == EXPECTED_TOTAL_QUADGRAMS
    assert len(counts) == EXPECTED_DISTINCT_QUADGRAMS
    assert max(counts.values()) == EXPECTED_MAX_QUADGRAM_FREQ
    assert len(EXPECTED_QUADGRAM_COUNTS) == EXPECTED_DISTINCT_QUADGRAMS
    assert max(EXPECTED_QUADGRAM_COUNTS.values()) \
        == EXPECTED_MAX_QUADGRAM_FREQ


def test_config_check_identifier_quadgram_no_quadgram_exact():
    ids = identifier_stream()
    assert sum(1 for x in ids if len(x) < 4) == EXPECTED_NO_QUADGRAM
    assert sum(1 for x in ids if not quadgrams(x)) == EXPECTED_NO_QUADGRAM


def test_config_check_identifier_quadgram_distribution_exact():
    assert dict(sorted(Counter(all_quadgrams()).items())) \
        == EXPECTED_QUADGRAM_COUNTS
    assert sum(EXPECTED_QUADGRAM_COUNTS.values()) \
        == EXPECTED_TOTAL_QUADGRAMS
    assert all(len(key) == 4 for key in EXPECTED_QUADGRAM_COUNTS)
    assert all(value > 0 for value in EXPECTED_QUADGRAM_COUNTS.values())


def test_config_check_identifier_quadgram_probes():
    assert quadgrams("abcdef") == ["abcd", "bcde", "cdef"]
    assert quadgrams("abcd") == ["abcd"]
    assert quadgrams("abc") == []
    assert quadgrams("") == []
    assert quadgrams("AbCdEf") == ["AbCd", "bCdE", "CdEf"]
    assert quadgrams("a_b_c") == ["a_b_", "_b_c"]


def test_config_check_identifier_quadgram_first_last_and_digest_exact():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    assert hashlib.sha256(repr(ids).encode()).hexdigest() \
        == EXPECTED_STREAM_SHA256


def test_config_check_doc_identifier_quadgram_anchors_empty():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
